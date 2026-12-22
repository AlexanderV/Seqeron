namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>A query that is generated and far from the start: <c>junk</c> symbols <c>z</c> (not in the text), then <paramref name="tail"/>. Every position of the match is above 2^31 when <paramref name="junk"/> is.</summary>
internal readonly struct FarQuery(long junk, string tail) : IQuery
{
    public long Length => junk + tail.Length;

    [System.Runtime.CompilerServices.MethodImpl(System.Runtime.CompilerServices.MethodImplOptions.AggressiveInlining)]
    public int At(long index) => index < junk ? 'z' : tail[(int)(index - junk)];

    public void Matched(long start, long occurrence, long length)
    {
    }
}

/// <summary>The cells of the far-query family (S3.3, the audit of the narrowing mutants of the query positions): the text is tiny and real (<c>abcab</c>, an index in memory), the query is <c>z^K abcab x</c>, so that the one match lies at the query position K, which is above 2^31 in the cells; the answers in closed form.</summary>
internal static class FarExpected
{
    internal const string Text = "abcab";
    internal const string Tail = "abcabx";
    internal const int Min = 3;

    internal static List<WideMatch> Matches(long k) => [new WideMatch(0, k, 5)];

    internal static string Query(long k) => new string('z', (int)k) + Tail;
}

/// <summary>S3.3, the far-query cells against the real index and the definition at small K (default stage): the engine over both navigators and the stream, on every kind.</summary>
[TestFixture]
public class WideFarQuerySelfTests
{
    [TestCase(0)]
    [TestCase(1)]
    [TestCase(7)]
    [TestCase(100)]
    public void TheFarQuery_GivesTheAnswersOfTheIntCodeAndTheClosedForms_OnEveryKindAndEveryPath(int k)
    {
        using EsaSuffixTree tree = WideRun.Memory(FarExpected.Text);
        string q = FarExpected.Query(k);
        var generated = new FarQuery(k, FarExpected.Tail);
        Assert.That(generated.Length, Is.EqualTo(q.Length));
        for (int i = 0; i < q.Length; i++) Assert.That(generated.At(i), Is.EqualTo((int)q[i]), $"at {i}");
        var source = new StringTextSource(FarExpected.Text);
        List<WideMatch> expected = FarExpected.Matches(k);
        Assert.That(WideRun.Diff(expected, WideRun.Of(SuffixTreeAlgorithms.FindMaximalExactMatchesByDefinition(source, q, FarExpected.Min))), Is.Null, "MEM by definition");
        Assert.That(WideRun.Diff(expected, WideRun.Of(SuffixTreeAlgorithms.FindMaximalUniqueMatchesByDefinition(source, q, FarExpected.Min, MumUniqueness.Both))), Is.Null, "MUM by definition");
        Assert.That(WideRun.Diff(expected, WideRun.IntAnchors(tree, q, FarExpected.Min)), Is.Null, "anchors by the int code");
        (string s, int inText, int inOther) = tree.LongestCommonSubstringInfo(q);
        Assert.That((s.Length, inOther, inText), Is.EqualTo((5, k, 0)), "LCS");

        NarrowWideNavigator narrow = WideNavigators.Narrow(tree.Index);
        LongWideNavigator wide = WideNavigators.Long(tree.Index);
        var mem = new ListSink([]);
        WideEngine.Mem<EsaNode, NarrowWideNavigator, FarQuery, ListSink>(ref narrow, generated, FarExpected.Min, MatchOrder.TextPosition, ref mem);
        Assert.That(WideRun.Diff(expected, mem.List), Is.Null, "MEM narrow");
        mem = new ListSink([]);
        WideEngine.Mem<EsaNode64, LongWideNavigator, FarQuery, ListSink>(ref wide, generated, FarExpected.Min, MatchOrder.TextPosition, ref mem);
        Assert.That(WideRun.Diff(expected, mem.List), Is.Null, "MEM long");
        foreach (MumUniqueness u in new[] { MumUniqueness.Reference, MumUniqueness.Both })
        {
            var mum = new ListSink([]);
            WideEngine.Mum<EsaNode, NarrowWideNavigator, FarQuery, ListSink>(ref narrow, generated, FarExpected.Min, u, ref mum);
            Assert.That(WideRun.Diff(expected, mum.List), Is.Null, $"MUM {u} narrow");
        }

        var anchors = new ListSink([]);
        WideEngine.Anchors<EsaNode, NarrowWideNavigator, FarQuery, ListSink>(ref narrow, generated, FarExpected.Min, ref anchors);
        Assert.That(WideRun.Diff(expected, anchors.List), Is.Null, "anchors narrow");
        LcsSummary first = WideEngine.LcsFirst<EsaNode, NarrowWideNavigator, FarQuery>(ref narrow, generated);
        Assert.That((first.Length, first.QueryStart, first.TextPosition), Is.EqualTo((5L, (long)k, 0L)), "LCS first pass");
        var ends = new LcsSummarySink();
        WideEngine.LcsOccurrences<EsaNode, NarrowWideNavigator, FarQuery, LcsSummarySink>(ref narrow, generated, first.Length, ref ends);
        Assert.That(ends.Ends.Select(e => (e.Query, e.Length, e.Announced, e.Count, e.Sum, e.Min, e.Max)), Is.EqualTo(new[] { ((long)k, 5L, 1L, 1L, (Int128)0, 0L, 0L) }), "LCS second pass");
        foreach (MatchKind kind in new[] { MatchKind.MaximalExact, MatchKind.MaximalUnique, MatchKind.Anchors, MatchKind.LongestCommonSubstring })
        {
            List<WideMatch> got = FarStream.Run(tree, kind, k, 3, out long consumed);
            Assert.That(WideRun.Diff(expected, got), Is.Null, $"stream {kind}");
            Assert.That(consumed, Is.EqualTo(q.Length), $"stream {kind}: the count of the symbols consumed");
        }
    }
}

/// <summary>The stream over the far query: chunks of the junk, then <c>abcab</c> as one chunk and the last symbol as another (so that a rescan at the end of the match reads the chunk before it).</summary>
internal static class FarStream
{
    internal static List<WideMatch> Run(EsaSuffixTree tree, MatchKind kind, long junk, int chunk, out long consumed)
    {
        using MatchStream stream = MatchStream.Create(tree, kind, FarExpected.Min, MumUniqueness.Both);
        var sink = new ListSink([]);
        char[] buffer = new char[chunk];
        Array.Fill(buffer, 'z');
        for (long from = 0; from < junk; from += chunk) stream.Feed(buffer.AsSpan(0, (int)Math.Min(chunk, junk - from)), ref sink);
        stream.Feed("abcab".AsSpan(), ref sink);
        stream.Feed("x".AsSpan(), ref sink);
        stream.Finish(ref sink);
        consumed = stream.Consumed;
        return sink.List;
    }
}

/// <summary>
/// S3.3, rows R3 and R7 (category <c>Large</c>, explicit): a tiny real index and a generated query of 2^31 + 5 junk symbols and then the text: every query position of every walk (the start of a match, the end of the first longest substring, the
/// announced start of a matched part, the base of a chunk) is above 2^31 - 1. Each cell walks 2^31 symbols that do not match anything, about a minute.
/// </summary>
[TestFixture]
[Category("Large")]
[Explicit("Heavy (S3.3): a query of 2^31 + 11 symbols over a text of 5; run with --filter FullyQualifiedName~WideFarQueryLargeTests")]
public class WideFarQueryLargeTests
{
    private const long K = (1L << 31) + 5;

    private static (EsaSuffixTree Tree, FarQuery Query) Setup() => (WideRun.Memory(FarExpected.Text), new FarQuery(K, FarExpected.Tail));

    [Test]
    public void Mem()
    {
        (EsaSuffixTree tree, FarQuery query) = Setup();
        using (tree)
        {
            NarrowWideNavigator nav = WideNavigators.Narrow(tree.Index);
            var sink = new ListSink([]);
            WideEngine.Mem<EsaNode, NarrowWideNavigator, FarQuery, ListSink>(ref nav, query, FarExpected.Min, MatchOrder.TextPosition, ref sink);
            Assert.That(WideRun.Diff(FarExpected.Matches(K), sink.List), Is.Null);
            sink = new ListSink([]);
            WideEngine.Mem<EsaNode, NarrowWideNavigator, FarQuery, ListSink>(ref nav, query, FarExpected.Min, MatchOrder.SuffixArray, ref sink);
            Assert.That(WideRun.Diff(FarExpected.Matches(K), sink.List), Is.Null, "suffix-array order");
        }
    }

    [Test]
    public void Mum()
    {
        (EsaSuffixTree tree, FarQuery query) = Setup();
        using (tree)
        {
            NarrowWideNavigator nav = WideNavigators.Narrow(tree.Index);
            foreach (MumUniqueness u in new[] { MumUniqueness.Reference, MumUniqueness.Both })
            {
                var sink = new ListSink([]);
                WideEngine.Mum<EsaNode, NarrowWideNavigator, FarQuery, ListSink>(ref nav, query, FarExpected.Min, u, ref sink);
                Assert.That(WideRun.Diff(FarExpected.Matches(K), sink.List), Is.Null, $"{u}");
            }
        }
    }

    [Test]
    public void AnchorsAndLcs()
    {
        (EsaSuffixTree tree, FarQuery query) = Setup();
        using (tree)
        {
            NarrowWideNavigator nav = WideNavigators.Narrow(tree.Index);
            var anchors = new ListSink([]);
            WideEngine.Anchors<EsaNode, NarrowWideNavigator, FarQuery, ListSink>(ref nav, query, FarExpected.Min, ref anchors);
            Assert.That(WideRun.Diff(FarExpected.Matches(K), anchors.List), Is.Null, "anchors");
            LcsSummary first = WideEngine.LcsFirst<EsaNode, NarrowWideNavigator, FarQuery>(ref nav, query);
            Assert.That((first.Length, first.QueryStart, first.TextPosition), Is.EqualTo((5L, K, 0L)), "LCS first pass");
            var ends = new LcsSummarySink();
            WideEngine.LcsOccurrences<EsaNode, NarrowWideNavigator, FarQuery, LcsSummarySink>(ref nav, query, first.Length, ref ends);
            Assert.That(ends.Ends.Select(e => (e.Query, e.Length, e.Announced, e.Count, e.Sum, e.Min, e.Max)), Is.EqualTo(new[] { (K, 5L, 1L, 1L, (Int128)0, 0L, 0L) }), "LCS second pass");
        }
    }

    [Test]
    public void Stream_EveryKind()
    {
        using EsaSuffixTree tree = WideRun.Memory(FarExpected.Text);
        foreach (MatchKind kind in new[] { MatchKind.MaximalExact, MatchKind.MaximalUnique, MatchKind.Anchors, MatchKind.LongestCommonSubstring })
        {
            long t = Environment.TickCount64;
            List<WideMatch> got = FarStream.Run(tree, kind, K, 1 << 20, out long consumed);
            Assert.That(consumed, Is.EqualTo(K + FarExpected.Tail.Length), $"{kind}: the count of the symbols consumed, above 2^31");
            TestContext.Out.WriteLine($"S33-REPORT definition=far-stream kind={kind} k={K} seconds={(Environment.TickCount64 - t) / 1000} matches={got.Count}");
            Assert.That(WideRun.Diff(FarExpected.Matches(K), got), Is.Null, $"{kind}");
        }
    }
}
