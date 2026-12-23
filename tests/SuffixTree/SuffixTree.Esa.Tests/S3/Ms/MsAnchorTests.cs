using SuffixTree.Esa.Tests.S3.Strands;
using SuffixTree.Esa.Tests.S3.Wide;
using MatchListSink = SuffixTree.Esa.Tests.S3.Wide.ListSink;
using ProductMatch = SuffixTree.Esa.StrandMatch;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>
/// S3.4, registered row R6 (G5): the exact-match anchors as a sink over the ms stream (one anchor per maximal run of end-indexed matching statistics of at least the minimum length, at its first peak, from the start-indexed events) equal
/// the production anchors (the <c>int</c> code and the 64-bit copy of S3.3) on every case of <c>S3Cases.QueryCases</c>, on the three strand modes, and through a chunked stream; no array grows with the query.
/// </summary>
[TestFixture]
public class MsAnchorTests
{
    private const int Cases = S3Cases.DefaultCases;

    private static IEnumerable<long> Minimums(QueryCase c) => new long[] { 1, 2, 3, 4, 5, 6, c.MinLength, c.Query.Length + 1 }.Distinct();

    [Test]
    public void Anchors_AsASinkOverTheStream_EqualTheProductionAnchors()
    {
        var tallies = new MsTallies();
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, Cases))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            foreach (long min in Minimums(c)) Check(tallies, c, tree, min, "memory");
            if (c.Index % MsRun.ContainerStride != 0) continue;
            using EsaSuffixTree? container = MsRun.Container(c.Text);
            if (container is not null) Check(tallies, c, container, c.MinLength, "container");
        }

        foreach (QueryCase c in S3Cases.LargerCases(S3Seeds.Default, 24))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            Check(tallies, c, tree, c.MinLength, "larger");
        }

        tallies.Report("default", "memory-and-container");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(tallies.Of("anchors-int").Cases, Is.GreaterThanOrEqualTo(Cases));
    }

    internal static void Check(MsTallies tallies, QueryCase c, EsaSuffixTree tree, long min, string where)
    {
        string label = $"{c} min={min} {where}";
        var sink = new MatchListSink([]);
        MatchingStatistics.FindExactMatchAnchors(tree, c.Query, min, ref sink);
        Tally ints = tallies.Of("anchors-int");
        ints.Count(1, 1, sink.List.Count);
        if (min <= int.MaxValue && WideRun.Diff(WideRun.IntAnchors(tree, c.Query, (int)min), sink.List) is { } d) ints.Differ($"{label}: {d}");
        Tally wide = tallies.Of("anchors-wide");
        wide.Count(1, 1, sink.List.Count);
        if (WideRun.Diff(WideRun.Anchors(tree, c.Query, min, WideVariant.Public), sink.List) is { } w) wide.Differ($"{label}: {w}");
        Tally chunks = tallies.Of("anchors-chunked");
        foreach (int size in new[] { 1, 5, 64 })
        {
            chunks.Count(1, 1, sink.List.Count);
            List<WideMatch> chunked = ChunkedAnchors(tree, c.Query, min, size);
            if (WideRun.Diff(sink.List, chunked) is { } k) chunks.Differ($"{label} chunk {size}: {k}");
        }
    }

    /// <summary>The anchors through a chunked stream: the sink is fed by <c>Feed</c> and <c>Finish</c>, and the last run is flushed by <c>Complete</c>.</summary>
    internal static List<WideMatch> ChunkedAnchors(EsaSuffixTree tree, string query, long min, int chunk)
    {
        var list = new List<WideMatch>();
        var anchors = new MatchingStatisticsAnchorSink<MatchListSink>(tree, min, new MatchListSink(list));
        using MatchingStatisticsStream stream = MatchingStatisticsStream.Create(tree);
        for (int from = 0; from < query.Length; from += chunk) stream.Feed(query.AsSpan(from, Math.Min(chunk, query.Length - from)), ref anchors);
        stream.Finish(ref anchors);
        anchors.Complete();
        return list;
    }

    [TestCase(false)]
    [TestCase(true)]
    public void Anchors_OnTheStrands_EqualTheProductionAnchorsOfTheReverseComplement(bool rna)
    {
        var tallies = new MsTallies();
        foreach (StrandCase c in StrandSupport.Cases(rna, S3Seeds.Default, Cases))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            StrandAlphabet alphabet = StrandSupport.AlphabetOf(c.Alphabet);
            int refused = StrandSupport.FirstRefused(c.Alphabet, c.Query);
            foreach (StrandMode mode in Enum.GetValues<StrandMode>())
            {
                foreach (long min in new long[] { 1, 2, c.MinLength, 5 })
                {
                    Tally tally = tallies.Of("anchors-strands");
                    tally.Count(1, 1, c.Query.Length);
                    var sink = new StrandListSink([]);
                    if (mode != StrandMode.Forward && refused >= 0)
                    {
                        Assert.Throws<ArgumentException>(() => MatchingStatistics.FindExactMatchAnchors(tree, c.Query, min, mode, alphabet, ref sink));
                        continue;
                    }

                    MatchingStatistics.FindExactMatchAnchors(tree, c.Query, min, mode, alphabet, ref sink);
                    var expected = new List<ProductMatch>();
                    if (mode != StrandMode.Reverse)
                        expected.AddRange(WideRun.IntAnchors(tree, c.Query, (int)min).Select(m => new ProductMatch(Strand.Forward, m.PositionInText, m.PositionInQuery, (int)m.Length, m.PositionInQuery)));
                    if (mode != StrandMode.Forward)
                    {
                        string rc = StrandsByDefinition.ReverseComplement(c.Query, c.Alphabet);
                        expected.AddRange(WideRun.IntAnchors(tree, rc, (int)min).Select(m => new ProductMatch(Strand.Reverse, m.PositionInText, m.PositionInQuery, (int)m.Length, c.Query.Length - (m.PositionInQuery + m.Length))));
                    }

                    if (!sink.List.SequenceEqual(expected)) tally.Differ($"{c} [{mode}] min={min}: {sink.List.Count} anchors against {expected.Count}");
                }
            }
        }

        tallies.Report("default", rna ? "memory-rna" : "memory-dna");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
    }

    [Test]
    public void AMinimumBelowOne_GivesNoAnchors_AsTheProductionCodeDoes()
    {
        using EsaSuffixTree tree = MsRun.Memory("banana");
        foreach (long min in new long[] { 0, -1, -5, long.MinValue })
        {
            var sink = new MatchListSink([]);
            MatchingStatistics.FindExactMatchAnchors(tree, "bandana", min, ref sink);
            Assert.That(sink.List, Is.Empty, $"min {min}");
        }
    }

    [Test]
    public void TheSinkItself_WithAMinimumBelowOne_GivesNoAnchors()
    {
        using EsaSuffixTree tree = MsRun.Memory("banana");
        foreach (long min in new long[] { 0, -1, long.MinValue })
        {
            var list = new List<WideMatch>();
            var anchors = new MatchingStatisticsAnchorSink<MatchListSink>(tree, min, new MatchListSink(list));
            MatchingStatistics.Stream(tree, "bandana", ref anchors);
            anchors.Complete();
            Assert.That(list, Is.Empty, $"min {min}");
        }

        var one = new List<WideMatch>();
        var atOne = new MatchingStatisticsAnchorSink<MatchListSink>(tree, 1, new MatchListSink(one));
        MatchingStatistics.Stream(tree, "bandana", ref atOne);
        atOne.Complete();
        Assert.That(one, Is.Not.Empty, "a minimum of 1 gives the anchors of every maximal run");
    }

    /// <summary>The documented example of the production code: text <c>aba</c>, query <c>ababa</c>, minimum 3: <c>(0, 0, 3)</c> and <c>(0, 2, 3)</c> (runs that overlap in the query by fewer than the minimum).</summary>
    [Test]
    public void TheDocumentedExample_AdjacentRunsMayOverlap()
    {
        using EsaSuffixTree tree = MsRun.Memory("aba");
        var sink = new MatchListSink([]);
        MatchingStatistics.FindExactMatchAnchors(tree, "ababa", 3, ref sink);
        Assert.That(sink.List, Is.EqualTo(new[] { new WideMatch(0, 0, 3), new WideMatch(0, 2, 3) }));
    }
}
