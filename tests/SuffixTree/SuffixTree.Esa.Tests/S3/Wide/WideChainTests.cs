namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>S3.3, the chain navigator and the closed forms of its cells against the real index and the definition, at small n (default stage).</summary>
[TestFixture]
public class WideChainSelfTests
{
    [TestCase(8)]
    [TestCase(20)]
    [TestCase(61)]
    public void TheChainNavigator_GivesTheAnswersOfTheRealIndex_OnEveryWalk(int n)
    {
        string text = new('a', n);
        using EsaSuffixTree tree = WideRun.Memory(text);
        var chain = new ChainNavigator(n);
        foreach (string q in new[] { new string('a', n + ChainExpected.Extra), new string('a', n - 2), new string('a', n) + "c", "c" + new string('a', n), "aacaaacaa", new string('a', 5) + "ca" + new string('a', n + 3) })
        {
            foreach (int min in new[] { 1, 2, n - ChainExpected.MinBelow, n })
            {
                var mem = new ListSink([]);
                WideEngine.Mem<EsaNode64, ChainNavigator, SpanQuery, ListSink>(ref chain, new SpanQuery(q), min, MatchOrder.TextPosition, ref mem);
                Assert.That(WideRun.Diff(WideRun.IntMem(tree, q, min), mem.List), Is.Null, $"MEM {q.Length} min {min}");
                foreach (MumUniqueness u in new[] { MumUniqueness.Both, MumUniqueness.Reference })
                {
                    var mum = new ListSink([]);
                    WideEngine.Mum<EsaNode64, ChainNavigator, SpanQuery, ListSink>(ref chain, new SpanQuery(q), min, u, ref mum);
                    Assert.That(WideRun.Diff(WideRun.IntMum(tree, q, min, u), mum.List), Is.Null, $"MUM {u} {q.Length} min {min}");
                }

                var anchors = new ListSink([]);
                WideEngine.Anchors<EsaNode64, ChainNavigator, SpanQuery, ListSink>(ref chain, new SpanQuery(q), min, ref anchors);
                Assert.That(WideRun.Diff(WideRun.IntAnchors(tree, q, min), anchors.List), Is.Null, $"anchors {q.Length} min {min}");
            }

            LcsSummary first = WideEngine.LcsFirst<EsaNode64, ChainNavigator, SpanQuery>(ref chain, new SpanQuery(q));
            (string s, int inText, int inOther) = tree.LongestCommonSubstringInfo(q);
            Assert.That((first.Length, first.QueryStart, first.TextPosition), Is.EqualTo(((long)s.Length, (long)inOther, (long)inText)), $"LCS {q.Length}");
        }
    }

    [TestCase(12)]
    [TestCase(40)]
    public void TheClosedFormsOfTheChainCells_EqualTheDefinition(int n)
    {
        string text = new('a', n);
        var source = new StringTextSource(text);
        string query = new('a', n + ChainExpected.Extra);
        Assert.That(WideRun.Diff(ChainExpected.Mem(n), WideRun.Of(SuffixTreeAlgorithms.FindMaximalExactMatchesByDefinition(source, query, (int)ChainExpected.Min(n)))), Is.Null, "MEM");
        Assert.That(WideRun.Diff(ChainExpected.MumReference(n), WideRun.Of(SuffixTreeAlgorithms.FindMaximalUniqueMatchesByDefinition(source, query, (int)ChainExpected.Min(n), MumUniqueness.Reference))), Is.Null, "MUM Reference");
        Assert.That(WideRun.Diff([], WideRun.Of(SuffixTreeAlgorithms.FindMaximalUniqueMatchesByDefinition(source, query, (int)ChainExpected.Min(n), MumUniqueness.Both))), Is.Null, "MUM Both of the long query is empty");
        Assert.That(WideRun.Diff(ChainExpected.MumBoth(n), WideRun.Of(SuffixTreeAlgorithms.FindMaximalUniqueMatchesByDefinition(source, text + "c", (int)ChainExpected.Min(n), MumUniqueness.Both))), Is.Null, "MUM Both of a^n c");
        using EsaSuffixTree tree = WideRun.Memory(text);
        Assert.That(WideRun.Diff(ChainExpected.Anchors(n), WideRun.IntAnchors(tree, query, (int)ChainExpected.Min(n))), Is.Null, "anchors");
    }
}

/// <summary>
/// S3.3, rows R3 and R7 (category <c>Large</c>, explicit): the walks of the 64-bit copies over the chain navigator at n = 2^31 + 10, with queries of n + 8 symbols that are generated (the one-call walk over a query that no span can hold) and fed in
/// chunks (the stream): matching lengths, node depths, edge offsets, query positions and text positions are above 2^31 in every walk. Each cell walks 2^31 symbols in minutes.
/// </summary>
[TestFixture]
[Category("Large")]
[Explicit("Heavy (S3.3): walks of 2^31 + 10 symbols over the chain navigator, minutes a cell; run with --filter FullyQualifiedName~WideChainLargeTests")]
public class WideChainLargeTests
{
    private const long N = (1L << 31) + 10;
    private const int Chunk = 1 << 20;
    private static readonly string Letters = new('a', Chunk);

    private static string Describe(string cell, long seconds, long count) => $"S33-REPORT definition=chain-{cell} n={N} seconds={seconds} matches={count}";

    private static List<WideMatch> Stream(MatchKind kind, MumUniqueness u, long min, long aCount, bool tailC, out long retainedMax)
    {
        var chain = new ChainNavigator(N);
        var sink = new ListSink([]);
        retainedMax = 0;
        using MatchStream stream = MatchStream.CreateOver<EsaNode64, ChainNavigator>(chain, null, kind, min, u, MatchOrder.TextPosition, Strand.Forward, null, 0);
        for (long from = 0; from < aCount; from += Chunk)
        {
            stream.Feed(Letters.AsSpan(0, (int)Math.Min(Chunk, aCount - from)), ref sink);
            retainedMax = Math.Max(retainedMax, stream.RetainedSymbols);
        }

        if (tailC) stream.Feed("c".AsSpan(), ref sink);
        stream.Finish(ref sink);
        return sink.List;
    }

    [Test]
    public void Mem_OneCallOverAGeneratedQueryOfMoreThanTwoToThe31Symbols()
    {
        var chain = new ChainNavigator(N);
        var sink = new ListSink([]);
        long t = Environment.TickCount64;
        WideEngine.Mem<EsaNode64, ChainNavigator, ChainQuery, ListSink>(ref chain, new ChainQuery(N + ChainExpected.Extra, false), ChainExpected.Min(N), MatchOrder.TextPosition, ref sink);
        TestContext.Out.WriteLine(Describe("mem-one-call", (Environment.TickCount64 - t) / 1000, sink.List.Count));
        Assert.That(WideRun.Diff(ChainExpected.Mem(N), sink.List), Is.Null);
    }

    [Test]
    public void Mem_Stream()
    {
        long t = Environment.TickCount64;
        List<WideMatch> got = Stream(MatchKind.MaximalExact, MumUniqueness.Both, ChainExpected.Min(N), N + ChainExpected.Extra, false, out long retained);
        TestContext.Out.WriteLine(Describe("mem-stream", (Environment.TickCount64 - t) / 1000, got.Count) + $" retainedMax={retained}");
        Assert.That(WideRun.Diff(ChainExpected.Mem(N), got), Is.Null);
        Assert.That(retained, Is.LessThanOrEqualTo(Chunk + 2));
    }

    [Test]
    public void MumReference_Stream()
    {
        long t = Environment.TickCount64;
        List<WideMatch> got = Stream(MatchKind.MaximalUnique, MumUniqueness.Reference, ChainExpected.Min(N), N + ChainExpected.Extra, false, out long retained);
        TestContext.Out.WriteLine(Describe("mum-reference-stream", (Environment.TickCount64 - t) / 1000, got.Count) + $" retainedMax={retained}");
        Assert.That(WideRun.Diff(ChainExpected.MumReference(N), got), Is.Null);
    }

    [Test]
    public void MumBoth_Stream()
    {
        long t = Environment.TickCount64;
        List<WideMatch> got = Stream(MatchKind.MaximalUnique, MumUniqueness.Both, ChainExpected.Min(N), N, true, out long retained);
        TestContext.Out.WriteLine(Describe("mum-both-stream", (Environment.TickCount64 - t) / 1000, got.Count) + $" retainedMax={retained}");
        Assert.That(WideRun.Diff(ChainExpected.MumBoth(N), got), Is.Null);
    }

    [Test]
    public void MumBoth_OneCallOverAGeneratedQuery()
    {
        var chain = new ChainNavigator(N);
        var sink = new ListSink([]);
        WideEngine.Mum<EsaNode64, ChainNavigator, ChainQuery, ListSink>(ref chain, new ChainQuery(N, true), ChainExpected.Min(N), MumUniqueness.Both, ref sink);
        Assert.That(WideRun.Diff(ChainExpected.MumBoth(N), sink.List), Is.Null);
    }

    [Test]
    public void Anchors_OneCallAndStream()
    {
        var chain = new ChainNavigator(N);
        var sink = new ListSink([]);
        WideEngine.Anchors<EsaNode64, ChainNavigator, ChainQuery, ListSink>(ref chain, new ChainQuery(N + ChainExpected.Extra, false), ChainExpected.Min(N), ref sink);
        Assert.That(WideRun.Diff(ChainExpected.Anchors(N), sink.List), Is.Null, "one call");
        List<WideMatch> got = Stream(MatchKind.Anchors, MumUniqueness.Both, ChainExpected.Min(N), N + ChainExpected.Extra, false, out long retained);
        Assert.That(WideRun.Diff(ChainExpected.Anchors(N), got), Is.Null, "stream");
        Assert.That(retained, Is.LessThanOrEqualTo(Chunk + 2));
    }

    [Test]
    public void Lcs_TwoPasses()
    {
        var chain = new ChainNavigator(N);
        var query = new ChainQuery(N + ChainExpected.Extra, false);
        LcsSummary first = WideEngine.LcsFirst<EsaNode64, ChainNavigator, ChainQuery>(ref chain, query);
        Assert.That((first.Length, first.QueryStart, first.TextPosition), Is.EqualTo((N, 0L, 0L)));
        var sink = new LcsListSink([], []);
        WideEngine.LcsOccurrences<EsaNode64, ChainNavigator, ChainQuery, LcsListSink>(ref chain, query, first.Length, ref sink);
        Assert.That(sink.Ends, Is.EqualTo(Enumerable.Range(0, ChainExpected.Extra + 1).Select(q => ((long)q, N, 1L))));
        Assert.That(sink.Texts.SelectMany(t => t), Is.All.EqualTo(0L));
        Assert.That(sink.Texts, Has.Count.EqualTo(ChainExpected.Extra + 1));
    }

    [Test]
    public void LcsKind_Stream()
    {
        List<WideMatch> got = Stream(MatchKind.LongestCommonSubstring, MumUniqueness.Both, 1, N + ChainExpected.Extra, false, out _);
        Assert.That(got, Is.EqualTo(new[] { new WideMatch(0, 0, N) }));
    }
}
