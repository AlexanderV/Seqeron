namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>S3.3, the long-edge navigator and the closed forms of its cells against the real index and the definition, at small m (default stage).</summary>
[TestFixture]
public class WideLongEdgeSelfTests
{
    [TestCase(1)]
    [TestCase(2)]
    [TestCase(3)]
    [TestCase(5)]
    [TestCase(12)]
    public void TheLongEdgeNavigator_GivesTheAnswersOfTheRealIndex_OnEveryWalk(int m)
    {
        string text = LongEdgeCase.TextOf(m);
        using EsaSuffixTree tree = WideRun.Memory(text);
        var nav = new LongEdgeNavigator(m);
        var queries = new List<string> { text, text[..^1], text[1..], "b" + new string('a', m), new string('a', m + 2), "xb", "yb" + new string('a', m) + "c", "bad", "cyb", new string('a', m) + "d", "b" + new string('a', m) + "dyb" };
        queries.AddRange(LongEdgeCase.All(m).Append(LongEdgeCase.Offset(m)).Select(c => c.Query()));
        foreach (string q in queries)
        {
            foreach (int min in new[] { 1, 2, m, m + 1, m + 2 })
            {
                var mem = new ListSink([]);
                WideEngine.Mem<EsaNode64, LongEdgeNavigator, SpanQuery, ListSink>(ref nav, new SpanQuery(q), min, MatchOrder.TextPosition, ref mem);
                Assert.That(WideRun.Diff(WideRun.IntMem(tree, q, min), mem.List), Is.Null, $"MEM {q} min {min}");
                foreach (MumUniqueness u in new[] { MumUniqueness.Both, MumUniqueness.Reference })
                {
                    var mum = new ListSink([]);
                    WideEngine.Mum<EsaNode64, LongEdgeNavigator, SpanQuery, ListSink>(ref nav, new SpanQuery(q), min, u, ref mum);
                    Assert.That(WideRun.Diff(WideRun.IntMum(tree, q, min, u), mum.List), Is.Null, $"MUM {u} {q} min {min}");
                }

                var anchors = new ListSink([]);
                WideEngine.Anchors<EsaNode64, LongEdgeNavigator, SpanQuery, ListSink>(ref nav, new SpanQuery(q), min, ref anchors);
                Assert.That(WideRun.Diff(WideRun.IntAnchors(tree, q, min), anchors.List), Is.Null, $"anchors {q} min {min}");
            }

            LcsSummary first = WideEngine.LcsFirst<EsaNode64, LongEdgeNavigator, SpanQuery>(ref nav, new SpanQuery(q));
            (string s, int inText, int inOther) = tree.LongestCommonSubstringInfo(q);
            Assert.That((first.Length, first.QueryStart, first.TextPosition), Is.EqualTo(((long)s.Length, (long)inOther, (long)inText)), $"LCS {q}");
            if (first.Length > 0)
            {
                var ends = new LcsListSink([], []);
                WideEngine.LcsOccurrences<EsaNode64, LongEdgeNavigator, SpanQuery, LcsListSink>(ref nav, new SpanQuery(q), first.Length, ref ends);
                List<(long Query, List<long> Text)> expectedEnds = WideRun.IntLcsEnds(tree, q);
                Assert.That(ends.Ends.Select(e => e.Query), Is.EqualTo(expectedEnds.Select(e => e.Query)), $"LCS ends {q}");
                for (int i = 0; i < expectedEnds.Count; i++) Assert.That(ends.Texts[i].Order(), Is.EqualTo(expectedEnds[i].Text.Order()), $"LCS texts of end {i} {q}");
            }
        }
    }

    [TestCase(2)]
    [TestCase(3)]
    [TestCase(5)]
    [TestCase(12)]
    [TestCase(40)]
    public void TheClosedFormsOfTheLongEdgeCells_EqualTheDefinition_AndTheGeneratedQueryEqualsTheString(int m)
    {
        string text = LongEdgeCase.TextOf(m);
        var source = new StringTextSource(text);
        using EsaSuffixTree tree = WideRun.Memory(text);
        foreach (LongEdgeCase c in LongEdgeCase.All(m).Append(LongEdgeCase.Offset(m)))
        {
            string q = c.Query();
            LongEdgeQuery generated = c.Generated;
            Assert.That(generated.Length, Is.EqualTo(q.Length), c.Name);
            for (int i = 0; i < q.Length; i++) Assert.That(generated.At(i), Is.EqualTo((int)q[i]), $"{c.Name} at {i}");
            Assert.That(WideRun.Diff(c.Mem, WideRun.Of(SuffixTreeAlgorithms.FindMaximalExactMatchesByDefinition(source, q, (int)c.Min))), Is.Null, $"{c.Name} MEM");
            Assert.That(WideRun.Diff(c.MumReference, WideRun.Of(SuffixTreeAlgorithms.FindMaximalUniqueMatchesByDefinition(source, q, (int)c.Min, MumUniqueness.Reference))), Is.Null, $"{c.Name} MUM reference");
            Assert.That(WideRun.Diff(c.MumBoth, WideRun.Of(SuffixTreeAlgorithms.FindMaximalUniqueMatchesByDefinition(source, q, (int)c.Min, MumUniqueness.Both))), Is.Null, $"{c.Name} MUM both");
            Assert.That(WideRun.Diff(c.Anchors, WideRun.IntAnchors(tree, q, (int)c.Min)), Is.Null, $"{c.Name} anchors");
            (string s, int inText, int inOther) = tree.LongestCommonSubstringInfo(q);
            Assert.That((s.Length, inOther, inText), Is.EqualTo(((int)c.LcsLength, (int)c.LcsQuery, (int)c.LcsText)), $"{c.Name} LCS");
            Assert.That(WideRun.IntLcsEnds(tree, q).Select(e => (e.Query, e.Text.Single())), Is.EqualTo(c.LcsEnds(m)), $"{c.Name}: the ends of the longest common substring");
            Assert.That(c.Mem, Is.Not.Empty, $"{c.Name}: a cell with no match checks nothing");
        }
    }
}

/// <summary>
/// S3.3, rows R3 and R7 (category <c>Large</c>, explicit): the walks of the 64-bit copies over the long-edge navigator with m = 2^31, whose tree has an internal edge of 2^31 + 1 symbols: the node depth after that edge, the length of
/// it when the rescan skips it, the offset into it when the rescan stops inside it, and the matching length of a query of 2^31 + 3 symbols are all above 2^31 - 1. Each cell walks 2^31 symbols per query in a minute or two.
/// </summary>
[TestFixture]
[Category("Large")]
[Explicit("Heavy (S3.3): walks of 2^31 + 3 symbols over the long-edge navigator, the MEM and MUM walks a minute or three a query (the walk visits every start), the others seconds; run with --filter FullyQualifiedName~WideLongEdgeLargeTests")]
public class WideLongEdgeLargeTests
{
    private const long M = 1L << 31;

    [Test]
    public void Mem()
    {
        var nav = new LongEdgeNavigator(M);
        foreach (LongEdgeCase c in LongEdgeCase.All(M).Where(c => c.Name != "y-b-a^m-d"))
        {
            var sink = new ListSink([]);
            long t = Environment.TickCount64;
            WideEngine.Mem<EsaNode64, LongEdgeNavigator, LongEdgeQuery, ListSink>(ref nav, c.Generated, c.Min, MatchOrder.TextPosition, ref sink);
            TestContext.Out.WriteLine($"S33-REPORT definition=longedge-mem query={c.Name} m={M} seconds={(Environment.TickCount64 - t) / 1000} matches={sink.List.Count}");
            Assert.That(WideRun.Diff(c.Mem, sink.List), Is.Null, c.Name);
        }
    }

    [Test]
    public void Mem_AtTwoToThe32_TheOffsetInsideTheLongEdgeThatA32BitNarrowingTurnsIntoAnotherSymbol()
    {
        const long m = 1L << 32;
        var nav = new LongEdgeNavigator(m);
        LongEdgeCase c = LongEdgeCase.Offset(m);
        var sink = new ListSink([]);
        long t = Environment.TickCount64;
        WideEngine.Mem<EsaNode64, LongEdgeNavigator, LongEdgeQuery, ListSink>(ref nav, c.Generated, c.Min, MatchOrder.TextPosition, ref sink);
        TestContext.Out.WriteLine($"S33-REPORT definition=longedge-mem32 query={c.Name} m={m} seconds={(Environment.TickCount64 - t) / 1000} matches={sink.List.Count}");
        Assert.That(WideRun.Diff(c.Mem, sink.List), Is.Null, c.Name);
    }

    [Test]
    public void Mum()
    {
        var nav = new LongEdgeNavigator(M);
        foreach (LongEdgeCase c in LongEdgeCase.All(M).Where(c => c.Name is "x-b-a^m-dd" or "b-a^m-c"))
        {
            foreach ((MumUniqueness u, List<WideMatch> expected) in new[] { (MumUniqueness.Reference, c.MumReference), (MumUniqueness.Both, c.MumBoth) })
            {
                var sink = new ListSink([]);
                long t = Environment.TickCount64;
                WideEngine.Mum<EsaNode64, LongEdgeNavigator, LongEdgeQuery, ListSink>(ref nav, c.Generated, c.Min, u, ref sink);
                TestContext.Out.WriteLine($"S33-REPORT definition=longedge-mum query={c.Name} uniqueness={u} m={M} seconds={(Environment.TickCount64 - t) / 1000} matches={sink.List.Count}");
                Assert.That(WideRun.Diff(expected, sink.List), Is.Null, $"{c.Name} {u}");
            }
        }
    }

    [Test]
    public void Anchors()
    {
        var nav = new LongEdgeNavigator(M);
        foreach (LongEdgeCase c in LongEdgeCase.All(M))
        {
            var sink = new ListSink([]);
            long t = Environment.TickCount64;
            WideEngine.Anchors<EsaNode64, LongEdgeNavigator, LongEdgeQuery, ListSink>(ref nav, c.Generated, c.Min, ref sink);
            TestContext.Out.WriteLine($"S33-REPORT definition=longedge-anchors query={c.Name} m={M} seconds={(Environment.TickCount64 - t) / 1000} matches={sink.List.Count}");
            Assert.That(WideRun.Diff(c.Anchors, sink.List), Is.Null, c.Name);
        }
    }

    [Test]
    public void Lcs()
    {
        var nav = new LongEdgeNavigator(M);
        foreach (LongEdgeCase c in LongEdgeCase.All(M))
        {
            long t = Environment.TickCount64;
            LcsSummary first = WideEngine.LcsFirst<EsaNode64, LongEdgeNavigator, LongEdgeQuery>(ref nav, c.Generated);
            Assert.That((first.Length, first.QueryStart, first.TextPosition), Is.EqualTo((c.LcsLength, c.LcsQuery, c.LcsText)), $"{c.Name}: the first pass");
            var sink = new LcsSummarySink();
            WideEngine.LcsOccurrences<EsaNode64, LongEdgeNavigator, LongEdgeQuery, LcsSummarySink>(ref nav, c.Generated, first.Length, ref sink);
            TestContext.Out.WriteLine($"S33-REPORT definition=longedge-lcs query={c.Name} m={M} seconds={(Environment.TickCount64 - t) / 1000} length={first.Length} ends={sink.Ends.Count}");
            Assert.That(sink.Ends.Select(e => (e.Query, e.Length, e.Announced, e.Count, e.Sum, e.Min, e.Max)),
                Is.EqualTo(c.LcsEnds(M).Select(e => (e.Query, c.LcsLength, 1L, 1L, (Int128)e.Text, e.Text, e.Text))), $"{c.Name}: the second pass");
        }
    }
}
