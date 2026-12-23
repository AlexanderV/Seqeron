using ProductMatch = SuffixTree.Esa.StrandMatch;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>
/// S3.4, what the entry points do with a sink that holds VALUES (a counter in a struct, not a list that is shared by reference): the sink that the caller passes by reference is given back with everything that it received, for every mode;
/// the refusals of the strand overloads come before any matching and name the letter; <c>Locate</c> writes what the interval and the span allow and not one position more.
/// </summary>
[TestFixture]
public class MsSinkSemanticsTests
{
    private const string Dna = "ACGTACGTTTGACGTCCA";

    private struct StrandCounter : IStrandMatchingStatisticsSink
    {
        internal long Events;
        internal long Forward;
        internal long SumLength;

        public void Add(in StrandMatchingStatistic value)
        {
            Events++;
            if (value.Strand == Strand.Forward) Forward++;
            SumLength += value.Length;
        }
    }

    private struct AnchorCounter : IStrandMatchSink
    {
        internal long Anchors;
        internal long Forward;
        internal long Reverse;

        public void Add(in ProductMatch match)
        {
            Anchors++;
            if (match.Strand == Strand.Forward) Forward++;
            else Reverse++;
        }
    }

    [TestCase(StrandMode.Forward)]
    [TestCase(StrandMode.Reverse)]
    [TestCase(StrandMode.Both)]
    public void TheStrandStream_GivesTheSinkBack_WithEveryValueItReceived(StrandMode mode)
    {
        using EsaSuffixTree tree = MsRun.Memory(Dna);
        string query = "ACGTACGGTTAC";
        var sink = new StrandCounter();
        MatchingStatistics.Stream(tree, query, mode, StrandAlphabet.Dna, ref sink);
        int strands = mode == StrandMode.Both ? 2 : 1;
        Assert.That(sink.Events, Is.EqualTo(strands * query.Length));
        Assert.That(sink.Forward, Is.EqualTo(mode == StrandMode.Reverse ? 0 : query.Length));
        Assert.That(sink.SumLength, Is.GreaterThan(0));
    }

    [TestCase(StrandMode.Forward)]
    [TestCase(StrandMode.Reverse)]
    [TestCase(StrandMode.Both)]
    public void TheStrandAnchors_GiveTheSinkBack_WithEveryAnchorOfEveryStrand(StrandMode mode)
    {
        using EsaSuffixTree tree = MsRun.Memory(Dna);
        string query = "ACGTACGTTTGACGTCCATGGACGTCAACGT";
        foreach (long min in new long[] { 1, 3, 5 })
        {
            var counter = new AnchorCounter();
            MatchingStatistics.FindExactMatchAnchors(tree, query, min, mode, StrandAlphabet.Dna, ref counter);
            var forward = new MatchListSinkOfWide();
            MatchingStatistics.FindExactMatchAnchors(tree, query, min, ref forward);
            Assert.That(counter.Forward, Is.EqualTo(mode == StrandMode.Reverse ? 0 : forward.List.Count), $"min {min}: the forward anchors");
            Assert.That(counter.Anchors, Is.EqualTo(counter.Forward + counter.Reverse));
            if (mode != StrandMode.Forward) Assert.That(counter.Reverse, Is.GreaterThan(0), $"min {min}: the reverse anchors");
            if (mode == StrandMode.Forward) Assert.That(counter.Reverse, Is.Zero);
        }
    }

    private struct MatchListSinkOfWide : IMatchSink
    {
        internal List<(long, long, long)> List { get; } = [];

        public MatchListSinkOfWide()
        {
        }

        public readonly void Add(long textPosition, long queryPosition, long length) => List.Add((textPosition, queryPosition, length));
    }

    [Test]
    public void FillWithAStrand_RefusesALetterWithoutAComplement_ByName_BeforeAnyMatching_AndTheForwardStrandNeedsNone()
    {
        using EsaSuffixTree tree = MsRun.Memory(Dna);
        var lengths = new long[6];
        var counts = new long[6];
        Array.Fill(lengths, -9);
        Array.Fill(counts, -9);
        ArgumentException e = Assert.Throws<ArgumentException>(() => MatchingStatistics.Fill(tree, "ACGTXA", Strand.Reverse, StrandAlphabet.Dna, lengths, counts))!;
        Assert.That(e.Message, Does.Contain("The letter 'X' (U+0058) at index 4 has no complement in the Dna alphabet."));
        Assert.That(lengths, Is.All.EqualTo(-9), "nothing was written before the refusal");
        Assert.That(counts, Is.All.EqualTo(-9));
        Assert.DoesNotThrow(() => MatchingStatistics.Fill(tree, "ACGTXA", Strand.Forward, null, lengths, counts), "the forward strand needs no complement");
        Assert.That(lengths[0], Is.GreaterThan(0));
    }

    private readonly struct StrandCollector(List<StrandMatchingStatistic> list) : IStrandMatchingStatisticsSink
    {
        public void Add(in StrandMatchingStatistic value) => list.Add(value);
    }

    [Test]
    public void FillWithTheReverseStrand_WalksTheComplementOfTheAlphabetGiven_AsTheStreamDoes()
    {
        using EsaSuffixTree tree = MsRun.Memory("ACGUUGCAUGGACCUAGCUA");
        string query = "UGCAUCGAUCCGAUGCAUGG";
        var lengths = new long[query.Length];
        var counts = new long[query.Length];
        MatchingStatistics.Fill(tree, query, Strand.Reverse, StrandAlphabet.Rna, lengths, counts);
        var events = new List<StrandMatchingStatistic>();
        var collector = new StrandCollector(events);
        MatchingStatistics.Stream(tree, query, StrandMode.Reverse, StrandAlphabet.Rna, ref collector);
        Assert.That(events, Has.Count.EqualTo(query.Length));
        foreach (StrandMatchingStatistic e in events)
        {
            Assert.That(lengths[e.QueryStart], Is.EqualTo(e.Length), $"start {e.QueryStart}");
            Assert.That(counts[e.QueryStart], Is.EqualTo(e.Length == 0 ? 0 : e.Count), $"start {e.QueryStart}");
        }

        Assert.That(lengths.Max(), Is.GreaterThan(2), "the reverse complement of the query occurs in the text");
        Assert.Throws<ArgumentException>(() => MatchingStatistics.Fill(tree, query, Strand.Reverse, StrandAlphabet.Dna, lengths, counts), "the DNA alphabet has no complement for U");
    }

    [Test]
    public void Locate_WritesWhatTheIntervalAndTheSpanAllow_AndNothingBeyond()
    {
        using EsaSuffixTree tree = MsRun.Memory("banana");
        // the suffixes in order: "" a ana anana banana na nana, at 6 5 3 1 0 4 2: the interval of "a" is [1, 3] and its positions are 5, 3, 1
        var big = new long[6];
        Array.Fill(big, -7);
        Assert.That(MatchingStatistics.Locate(tree, 1, 3, 0, big), Is.EqualTo(3));
        Assert.That(big, Is.EqualTo(new long[] { 5, 3, 1, -7, -7, -7 }), "three positions and the sentinels after them untouched");
        Array.Fill(big, -7);
        Assert.That(MatchingStatistics.Locate(tree, 1, 3, 1, big), Is.EqualTo(2));
        Assert.That(big, Is.EqualTo(new long[] { 3, 1, -7, -7, -7, -7 }));
        Array.Fill(big, -7);
        Assert.That(MatchingStatistics.Locate(tree, 1, 3, 0, big.AsSpan(0, 2)), Is.EqualTo(2), "a span shorter than the interval takes a page");
        Assert.That(big, Is.EqualTo(new long[] { 5, 3, -7, -7, -7, -7 }));
        Assert.That(MatchingStatistics.Locate(tree, 1, 3, 3, big), Is.Zero, "everything skipped");
        Assert.That(MatchingStatistics.Locate(tree, 1, 3, 7, big), Is.Zero, "more skipped than there is");
        Assert.That(MatchingStatistics.Locate(tree, 0, -1, 0, big), Is.Zero, "the empty interval of an empty match");
        Assert.Throws<ArgumentOutOfRangeException>(() => MatchingStatistics.Locate(tree, 1, 3, -1, big));
        Assert.Throws<ArgumentOutOfRangeException>(() => MatchingStatistics.Locate(tree, 0, 3, 0, big));
        Assert.Throws<ArgumentOutOfRangeException>(() => MatchingStatistics.Locate(tree, 1, 7, 0, big));
    }
}
