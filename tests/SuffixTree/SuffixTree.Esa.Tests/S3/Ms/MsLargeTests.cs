using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.S3.Wide;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>
/// The long navigator of the matching statistics over the generated sections of a closed-form text at any n (S3.4): the suffix array, PSI and the RMQ levels as readers of 5 bytes, the LCP array as U64, the packed child cells, as
/// <see cref="NavRig"/> makes them, with the cells exposed for the depth of a locus: no memory at any n.
/// </summary>
internal sealed class MsRig
{
    internal MsRig(ClosedFormText f)
    {
        Form = f;
        long n = f.Length;
        CompactLcp lcp = GenDescent.Lcp64(f);
        PosSource sa = PosSource.Of(new PosGen<W5>(f, GenSection.Sa));
        PosSource psi = PosSource.Of(new PosGen<W5>(f, GenSection.Psi));
        WideLcpPyramid ranges = WideLcpPyramid.FromLevels(lcp, SesaFormat.RmqFanout, PosSource.Of(new PosGen<W5>(f, GenSection.Rmq)));
        EsaNavigationPack pack = EsaNavigationPack.FromSources(n, sa, psi, ranges);
        IWideCells cells = f.HasChildTable
            ? new WideCells<CheckedAccess, PosGen<W5>, PosGen<W8>>(new PosGen<W5>(f, GenSection.ChildPacked), new PosGen<W8>(f, GenSection.LcpBase), lcp, tagged: false, n)
            : new NoCells();
        var letters = new GenLetters(f);
        Navigator = new LongMsNavigator(new EsaNavigator64(n, sa, cells, letters, () => pack, mapped: true), pack, cells, sa, letters, n, mapped: true, verifyPsi: true);
    }

    internal ClosedFormText Form { get; }

    internal LongMsNavigator Navigator { get; }
}

/// <summary>Stops a walk from inside a sink after the events that a cell wants (a sink that throws ends the call, which is what a caller who reads the first events of a walk of 2^31 symbols does).</summary>
public sealed class StopTheWalkException : Exception
{
}

/// <summary>Keeps the first events and stops the walk.</summary>
internal readonly struct MsStopAfterSink(List<MsEvent> events, int stopAfter) : IMatchingStatisticsSink
{
    public void Add(long queryStart, long length, long lo, long hi)
    {
        events.Add(new MsEvent(queryStart, length, lo, hi));
        if (events.Count >= stopAfter) throw new StopTheWalkException();
    }
}

/// <summary>
/// S3.4, G6 (b) and the registered row R7 (b) and (c) (category <c>Large</c>, explicit): the wide instantiation of the walk over the generated sections of <c>a^n</c>, <c>(ab)^m</c> and <c>(a^1000 b)*</c> at n = 2^31 + 10 (ranks, counts and depths above
/// 2^31) against the closed forms of the texts (<c>ClosedFormText.RangeOf</c> and <c>RangeOfFactor</c>, themselves checked against the definitions at small n by the S2 tests): on queries of 3,000 symbols the length of every event is the largest length whose
/// string has a non-empty range, the interval is that range, and the next longer string has none; a stream cell feeds the text itself and one more letter (the match in flight is 2^31 + 10 symbols long) and reads the first events, whose intervals are the ranges
/// of the suffixes of the text. One cell per process (the stream cells run minutes): <c>--filter FullyQualifiedName~MsLargeTests.TheDeepStream</c>. The public path over a sparse container above the stated n is the last test.
/// </summary>
[TestFixture]
[Category("Large")]
[Explicit(ExplicitReason)]
public class MsLargeTests : LargeFixtureBase
{
    private const long TwoTo31 = 1L << 31;
    private const int QueryLength = 3000;
    private const int Chunk = 1 << 20;

    private static IEnumerable<(string Name, string Query)> Queries(PeriodicText t)
    {
        foreach ((string name, string query, long _) in WideLargeSelfTests.CellQueries(t, QueryLength)) yield return (name, query);
        var rng = new SplitMix64((ulong)(t.N + (t.P * 31)));
        yield return ("random-ab", new string(Enumerable.Range(0, QueryLength).Select(_ => rng.Next() % 5 == 0 ? 'b' : 'a').ToArray()));
        yield return ("a-then-b", new string('a', 1500) + "b" + new string('a', 1499));
    }

    private static void CheckEvents(ClosedFormText form, PeriodicText t, string name, string query, List<MsEvent> events)
    {
        Assert.That(events, Has.Count.EqualTo(query.Length), $"{t} {name}: one event per start");
        int checkedAboveTwoTo31 = 0;
        for (int i = 0; i < events.Count; i++)
        {
            MsEvent e = events[i];
            Assert.That(e.QueryStart, Is.EqualTo(i), $"{t} {name}: the start");
            if (e.Length == 0)
            {
                Assert.That((e.Lo, e.Hi), Is.EqualTo((0L, -1L)), $"{t} {name} start {i}");
                Assert.That(form.RangeOf(query.AsSpan(i, 1)).IsEmpty, Is.True, $"{t} {name} start {i}: the letter is not in the text");
                continue;
            }

            RankRange range = form.RangeOf(query.AsSpan(i, (int)e.Length));
            Assert.That(range.IsEmpty, Is.False, $"{t} {name} start {i}: the matched string occurs");
            Assert.That((e.Lo, e.Hi), Is.EqualTo((range.First, range.Last)), $"{t} {name} start {i}: the interval of length {e.Length}");
            if (i + e.Length < query.Length) Assert.That(form.RangeOf(query.AsSpan(i, (int)e.Length + 1)).IsEmpty, Is.True, $"{t} {name} start {i}: the match is maximal");
            if (e.Hi >= TwoTo31) checkedAboveTwoTo31++;
        }

        TestContext.Out.WriteLine($"S34-REPORT definition=large-ms text={t} query={name} starts={events.Count} intervalsWithRanksAbove2e31={checkedAboveTwoTo31} maxLength={events.Max(e => e.Length)}");
    }

    private static void ShortQueries(PeriodicText t)
    {
        var rig = new MsRig(WideRig.FormOf(t));
        LongMsNavigator nav = rig.Navigator;
        foreach ((string name, string query) in Queries(t))
        {
            var sink = new MsListSink([]);
            MsEngine.Run<LongMsNavigator, SpanQuery, MsListSink>(ref nav, new SpanQuery(query), ref sink);
            CheckEvents(rig.Form, t, name, query, sink.List);
        }
    }

    [TestCase(TwoTo31 + 10)]
    public void WidePack_Above2e31_EqualsTheClosedForm_APowerN(long n) => ShortQueries(PeriodicText.APower(n));

    [TestCase(TwoTo31 + 10)]
    public void WidePack_Above2e31_EqualsTheClosedForm_PeriodicAbm(long n) => ShortQueries(PeriodicText.Ab(n));

    [TestCase(TwoTo31 + 10)]
    public void WidePack_Above2e31_EqualsTheClosedForm_APowKB(long n) => ShortQueries(PeriodicText.AkB(n, 1000));

    private static void DeepStream(PeriodicText t)
    {
        var rig = new MsRig(WideRig.FormOf(t));
        var events = new List<MsEvent>();
        var sink = new MsStopAfterSink(events, 3);
        using MatchingStatisticsStream stream = MatchingStatisticsStream.CreateOver(rig.Navigator, null, Strand.Forward, null, 0);
        var buffer = new char[Chunk];
        try
        {
            for (long from = 0; from < t.N; from += Chunk)
            {
                int len = (int)Math.Min(Chunk, t.N - from);
                t.Fill(from, buffer.AsSpan(0, len));
                stream.Feed(buffer.AsSpan(0, len), ref sink);
            }

            Assert.That(events, Is.Empty, "every start is undecided while the match reaches the end of what was fed");
            stream.Feed("c", ref sink);
            Assert.Fail("the sink stops the walk after three events");
        }
        catch (StopTheWalkException)
        {
        }

        Assert.That(events, Has.Count.EqualTo(3));
        for (int s = 0; s < 3; s++)
        {
            RankRange range = rig.Form.RangeOfFactor(s, t.N - s);
            TestContext.Out.WriteLine($"S34-REPORT definition=large-ms-deep text={t} start={s} length={events[s].Length} lo={events[s].Lo} hi={events[s].Hi}");
            Assert.That(events[s], Is.EqualTo(new MsEvent(s, t.N - s, range.First, range.Last)), $"{t} start {s}: the suffix of the text of {t.N - s} symbols");
        }
    }

    [TestCase(TwoTo31 + 10)]
    public void TheDeepStream_APowerN(long n) => DeepStream(PeriodicText.APower(n));

    [TestCase(TwoTo31 + 10)]
    public void TheDeepStream_PeriodicAbm(long n) => DeepStream(PeriodicText.Ab(n));

    [TestCase(TwoTo31 + 10)]
    public void TheDeepStream_APowKB(long n) => DeepStream(PeriodicText.AkB(n, 1000));

    /// <summary>
    /// <c>Locate</c> over the top ranks of a container of 2^31 + 10 symbols (a hole with the real bytes of both ends, 5-byte positions): the ranks and the positions are above 2^31 / below it, the page starts at a rank above 2^31. The closed form of
    /// <c>a^n</c>: <c>SA[r] = n - r</c>.
    /// </summary>
    [Test]
    public void Locate_AtTheTopRanksAbove2e31_ReadsThePositionsOfTheClosedForm()
    {
        long n = TwoTo31 + 10;
        ClosedFormText f = new PowerOfA(n);
        SparseSpec spec = SparseSpec.For(f, 0, psi: true, rmq: false);
        string path = WriteContainer("ms-locate", spec, SparseContainer.EndPatches(f, SparseContainer.Plan(spec), 4096));
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Checked });
        var positions = new long[8];
        Assert.That(MatchingStatistics.Locate(tree, n - 5, n, 2, positions), Is.EqualTo(4));
        Assert.That(positions.Take(4), Is.EqualTo(new long[] { 3, 2, 1, 0 }), "ranks n - 3 .. n of the interval [n - 5, n] after skipping two");
        Assert.That(MatchingStatistics.Locate(tree, TwoTo31 + 6, n, 0, positions), Is.EqualTo(5));
        Assert.That(positions.Take(5), Is.EqualTo(new long[] { 4, 3, 2, 1, 0 }), "a page that starts at a rank above 2^31");
        Assert.That(MatchingStatistics.Locate(tree, TwoTo31 + 6, n, 3, positions.AsSpan(0, 1)), Is.EqualTo(1));
        Assert.That(positions[0], Is.EqualTo(1), "the skip is added to a rank above 2^31 before it is read");
        TestContext.Out.WriteLine("S34-REPORT definition=locate-above-2e31 n=" + n);
    }

    /// <summary>R7 (c): over a sparse container (a hole: a few MB on disk) of one symbol more than the stated n, without the RMQ section, the public members refuse by name before they read anything; with the section they do not refuse on the limit.</summary>
    [Test]
    public void AboveTheStatedN_IsUnsupportedByName_OverASparseContainer()
    {
        long n = MatchingStatistics.MaxHeapPyramidSymbols + 1;
        ClosedFormText f = new PowerOfA(n);
        SparseSpec spec = SparseSpec.For(f, 0, psi: true, rmq: false);
        string path = WriteContainer("ms-limit", spec, SparseContainer.EndPatches(f, SparseContainer.Plan(spec), 4096));
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path, new EsaOpenOptions { Validation = EsaValidationLevel.Header, Access = EsaAccessMode.Checked });
        var sink = new MsSumSink();
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => MatchingStatistics.Stream(tree, "aaa", ref sink))!;
        TestContext.Out.WriteLine("S34-REPORT definition=limit-refusal message=" + e.Message);
        Assert.That(e.Message, Does.Contain(n.ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Contain(MatchingStatistics.MaxHeapPyramidSymbols.ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Contain("IncludeRmq"));
        Assert.Throws<NotSupportedException>(() => MatchingStatistics.Fill(tree, "aaa", new int[3]));
        Assert.Throws<NotSupportedException>(() => MatchingStatisticsStream.Create(tree));
        Assert.That(sink.Starts, Is.Zero, "nothing was walked");
    }
}
