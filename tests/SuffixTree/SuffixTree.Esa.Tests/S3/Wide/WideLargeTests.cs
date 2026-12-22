using SuffixTree.Esa.Tests.Large;

namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>
/// S3.3, G2 and the registered row R3 (category <c>Large</c>, explicit): the 64-bit walk over the generated sections of <c>a^n</c>, <c>(ab)^m</c> and <c>(a^1000 b)*</c> at n = 2^31 + 10 and 2^32 + 10, against the closed forms
/// of <see cref="PeriodicOracle"/> (themselves checked against the definitions at small n by <see cref="WideLargeSelfTests"/>): MEM (the count, the sums of the three fields, the first and the last 16 matches), the longest common
/// substring (the length, the ends in the query, the count, the sum and the extremes of the text positions of each end), and the MUM sets of two queries as long as the text, fed in chunks of 2^20 symbols through a
/// <see cref="MatchStream"/> (a string unique in a periodic text is longer than n - period, more than a span holds). The text positions, the depths and the lengths are above 2^31 here.
/// </summary>
[TestFixture]
[Category("Large")]
[Explicit(ExplicitReason)]
public class WideLargeTests : LargeFixtureBase
{
    private const long TwoTo31 = 1L << 31;
    private const long TwoTo32 = 1L << 32;
    private const int Chunk = 1 << 20;

    private const int QueryLength = 3000;

    private static void Mem(PeriodicText t)
    {
        var rig = new WideRig(WideRig.FormOf(t));
        LongWideNavigator nav = rig.Navigator;
        foreach ((string name, string query, long min) in WideLargeSelfTests.CellQueries(t, QueryLength))
        {
            List<MemGroup> groups = PeriodicOracle.MemGroups(t, query, min);
            MemSummary expected = PeriodicOracle.Summary(groups);
            long maxPerStart = groups.GroupBy(g => g.Query).Select(g => g.Sum(x => x.Count)).DefaultIfEmpty(0).Max();
            MatchOrder order = maxPerStart <= WideMatching.MaxSortedHitsPerStart ? MatchOrder.TextPosition : MatchOrder.SuffixArray;
            var sink = new SummarySink();
            WideEngine.Mem<EsaNode64, LongWideNavigator, SpanQuery, SummarySink>(ref nav, new SpanQuery(query), min, order, ref sink);
            TestContext.Out.WriteLine($"S33-REPORT definition=large-mem text={t} query={name} order={order} {sink}");
            Assert.That((sink.Count, sink.SumText, sink.SumQuery, sink.SumLength), Is.EqualTo((expected.Count, expected.SumText, expected.SumQuery, expected.SumLength)), $"{t} {name}: the count and the sums");
            if (order == MatchOrder.TextPosition)
            {
                Assert.That(sink.First, Is.EqualTo(expected.First), $"{t} {name}: the first matches");
                Assert.That(sink.Last, Is.EqualTo(expected.Last), $"{t} {name}: the last matches");
            }
        }
    }

    private static void Lcs(PeriodicText t)
    {
        var rig = new WideRig(WideRig.FormOf(t));
        LongWideNavigator nav = rig.Navigator;
        foreach ((string name, string query, long _) in WideLargeSelfTests.CellQueries(t, QueryLength))
        {
            (long length, List<LcsGroup> ends) = PeriodicOracle.Lcs(t, query);
            LcsSummary first = WideEngine.LcsFirst<EsaNode64, LongWideNavigator, SpanQuery>(ref nav, new SpanQuery(query));
            Assert.That(first.Length, Is.EqualTo(length), $"{t} {name}: the length");
            if (length == 0) continue;
            Assert.That(first.QueryStart, Is.EqualTo(ends[0].Query), $"{t} {name}: the first end");
            Assert.That(first.TextPosition, Is.InRange(ends[0].MinText, ends[0].MaxText), $"{t} {name}: an occurrence in the text");
            var sink = new LcsSummarySink();
            WideEngine.LcsOccurrences<EsaNode64, LongWideNavigator, SpanQuery, LcsSummarySink>(ref nav, new SpanQuery(query), length, ref sink);
            TestContext.Out.WriteLine($"S33-REPORT definition=large-lcs text={t} query={name} length={length} ends={sink.Ends.Count} firstEndOccurrences={(sink.Ends.Count > 0 ? sink.Ends[0].Count : 0)}");
            Assert.That(sink.Ends.Select(e => (e.Query, e.Length, e.Announced, e.Count, e.Sum, e.Min, e.Max)),
                Is.EqualTo(ends.Select(e => (e.Query, length, e.Count, e.Count, e.SumText, e.MinText, e.MaxText))), $"{t} {name}: the ends and their text positions");
        }
    }

    private static void Anchors(PeriodicText t)
    {
        var rig = new WideRig(WideRig.FormOf(t));
        LongWideNavigator nav = rig.Navigator;
        foreach ((string name, string query, long min) in WideLargeSelfTests.AnchorQueries(t, QueryLength))
        {
            List<(long Query, long Length)> expected = PeriodicOracle.Anchors(t, query, min);
            var sink = new ListSink([]);
            WideEngine.Anchors<EsaNode64, LongWideNavigator, SpanQuery, ListSink>(ref nav, new SpanQuery(query), min, ref sink);
            TestContext.Out.WriteLine($"S33-REPORT definition=large-anchors text={t} query={name} min={min} anchors={sink.List.Count}");
            Assert.That(sink.List.Select(m => (m.PositionInQuery, m.Length)), Is.EqualTo(expected), $"{t} {name}: the anchors (query start, length)");
            foreach (WideMatch m in sink.List)
            {
                Assert.That(PeriodicOracle.OccursAt(t, m.PositionInText, query, m.PositionInQuery, m.Length), Is.True, $"{t} {name}: the text position {m.PositionInText} of the anchor at {m.PositionInQuery} is an occurrence");
            }
        }
    }

    private static void Mum(PeriodicText t)
    {
        var rig = new WideRig(WideRig.FormOf(t));
        long min = t.P + 1;
        foreach ((int which, MumUniqueness u) in new[] { (1, MumUniqueness.Reference), (2, MumUniqueness.Both) })
        {
            (string name, List<WideMatch> reference, List<WideMatch> both) = WideLargeSelfTests.MumExpected(t, which);
            long length = which == 1 ? t.N + (2 * t.P) + 3 : t.N;
            var sink = new ListSink([]);
            long retained = 0;
            using MatchStream stream = MatchStream.CreateOver<EsaNode64, LongWideNavigator>(rig.Navigator, null, MatchKind.MaximalUnique, min, u, MatchOrder.TextPosition, Strand.Forward, null, 0);
            var buffer = new char[Chunk];
            for (long from = 0; from < length; from += Chunk)
            {
                int len = (int)Math.Min(Chunk, length - from);
                t.Fill(from, buffer.AsSpan(0, len));
                if (which == 2 && from + len == t.N) buffer[len - 1] = 'c';
                stream.Feed(buffer.AsSpan(0, len), ref sink);
                retained = Math.Max(retained, stream.RetainedSymbols);
            }

            stream.Finish(ref sink);
            TestContext.Out.WriteLine($"S33-REPORT definition=large-mum text={t} query={name} uniqueness={u} matches={sink.List.Count} queryLength={length} retainedMax={retained}");
            Assert.That(sink.List, Is.EqualTo(u == MumUniqueness.Both ? both : reference), $"{t} {name} {u}");
            Assert.That(retained, Is.LessThanOrEqualTo(Chunk + 2), "the retained window stays at one chunk whatever the length of the match in flight");
        }
    }

    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void ClosedForm_APowerN_At2e31Plus10_And2e32Plus10_Mem(long n) => Mem(PeriodicText.APower(n));

    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void ClosedForm_APowerN_At2e31Plus10_And2e32Plus10_Lcs(long n) => Lcs(PeriodicText.APower(n));

    [TestCase((1L << 26) + 10)]
    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void ClosedForm_APowerN_At2e31Plus10_And2e32Plus10_Mum(long n) => Mum(PeriodicText.APower(n));

    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void ClosedForm_PeriodicAbm_At2e31Plus10_And2e32Plus10_Mem(long n) => Mem(PeriodicText.Ab(n));

    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void ClosedForm_PeriodicAbm_At2e31Plus10_And2e32Plus10_Lcs(long n) => Lcs(PeriodicText.Ab(n));

    [TestCase((1L << 26) + 10)]
    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void ClosedForm_PeriodicAbm_At2e31Plus10_And2e32Plus10_Mum(long n) => Mum(PeriodicText.Ab(n));

    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void ClosedForm_APowKB_At2e31Plus10_And2e32Plus10_Mem(long n) => Mem(PeriodicText.AkB(n, 1000));

    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void ClosedForm_APowKB_At2e31Plus10_And2e32Plus10_Lcs(long n) => Lcs(PeriodicText.AkB(n, 1000));

    [TestCase((1L << 26) + 10)]
    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void ClosedForm_APowKB_At2e31Plus10_And2e32Plus10_Mum(long n) => Mum(PeriodicText.AkB(n, 1000));
    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void ClosedForm_APowerN_At2e31Plus10_And2e32Plus10_Anchors(long n) => Anchors(PeriodicText.APower(n));

    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void ClosedForm_PeriodicAbm_At2e31Plus10_And2e32Plus10_Anchors(long n) => Anchors(PeriodicText.Ab(n));

    [TestCase(TwoTo31 + 10)]
    [TestCase(TwoTo32 + 10)]
    public void ClosedForm_APowKB_At2e31Plus10_And2e32Plus10_Anchors(long n) => Anchors(PeriodicText.AkB(n, 1000));
}
