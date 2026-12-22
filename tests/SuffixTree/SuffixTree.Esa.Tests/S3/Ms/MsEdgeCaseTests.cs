using ProductMatch = SuffixTree.Esa.StrandMatch;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>
/// S3.4, registered rows R14 (the conventions and the edge cases, each named with its worked example) and the plan's names <c>ZeroLength_MapsToCountZero</c> and <c>EmptyQuery_QueryLongerThanText</c>. The worked examples are the
/// known answers of DEFINITIONS.md sections 1, 3 and 6, computed by hand before the code; they run on every instantiation of the loop that applies.
/// </summary>
[TestFixture]
public class MsEdgeCaseTests
{
    private static readonly long[] BananaBandanaLengths = [3, 2, 1, 0, 3, 2, 1];
    private static readonly long[] BananaBandanaCounts = [1, 2, 2, 0, 2, 2, 3];

    private static void ForEachVariant(EsaSuffixTree tree, Action<MsVariant> check)
    {
        foreach (MsVariant v in MsRun.Variants)
        {
            if (MsRun.Applies(tree, v)) check(v);
        }
    }

    [Test]
    public void ZeroLength_MapsToCountZero()
    {
        using EsaSuffixTree tree = MsRun.Memory("banana");
        ForEachVariant(tree, v =>
        {
            List<MsEvent> events = MsRun.Events(tree, "bandana", v);
            Assert.That(events.Select(e => e.Length), Is.EqualTo(BananaBandanaLengths), v.ToString());
            Assert.That(events.Select(e => e.Length == 0 ? 0 : e.Count), Is.EqualTo(BananaBandanaCounts), v.ToString());
            Assert.That(events[3], Is.EqualTo(new MsEvent(3, 0, 0, -1)), $"{v}: the empty match is (start, 0, 0, -1): count 0, no positions");
            Assert.That(events[3].Count, Is.Zero);
        });
        var lengths = new long[7];
        var counts = new long[7];
        MatchingStatistics.Fill(tree, "bandana", Strand.Forward, null, lengths, counts);
        Assert.That(lengths, Is.EqualTo(BananaBandanaLengths));
        Assert.That(counts, Is.EqualTo(BananaBandanaCounts));
        Assert.That(MatchingStatistics.Locate(tree, 0, -1, 0, new long[4]), Is.Zero, "an empty interval has no position");
    }

    [Test]
    public void EmptyQuery_QueryLongerThanText()
    {
        using EsaSuffixTree banana = MsRun.Memory("banana");
        ForEachVariant(banana, v => Assert.That(MsRun.Events(banana, string.Empty, v), Is.Empty, $"{v}: the empty query gives no event"));
        MatchingStatistics.Fill(banana, string.Empty, Span<int>.Empty);
        using EsaSuffixTree ab = MsRun.Memory("ab");
        ForEachVariant(ab, v =>
        {
            List<MsEvent> events = MsRun.Events(ab, "ababab", v);
            Assert.That(events.Select(e => e.Length), Is.EqualTo(new long[] { 2, 1, 2, 1, 2, 1 }), $"{v}: a query longer than the text");
            Assert.That(events.Select(e => e.Count), Is.EqualTo(new long[] { 1, 1, 1, 1, 1, 1 }));
        });
    }

    [Test]
    public void Convention01_TheEmptyText_GivesZeroLengthEvents()
    {
        using EsaSuffixTree empty = MsRun.Memory(string.Empty);
        ForEachVariant(empty, v =>
        {
            List<MsEvent> events = MsRun.Events(empty, "abc", v);
            Assert.That(events, Is.EqualTo(new[] { new MsEvent(0, 0, 0, -1), new MsEvent(1, 0, 0, -1), new MsEvent(2, 0, 0, -1) }), v.ToString());
        });
    }

    [Test]
    public void Convention02_NAndIupacLettersAreOrdinaryLetters()
    {
        // N matches only an N of the text, R only an R: no wildcard
        using EsaSuffixTree tree = MsRun.Memory("ACNGTRAG");
        ForEachVariant(tree, v =>
        {
            List<MsEvent> events = MsRun.Events(tree, "ANGAN", v);
            Assert.That(events.Select(e => e.Length), Is.EqualTo(new long[] { 1, 2, 1, 1, 1 }), $"{v}: A, then N G, then G, then A, then N");
            Assert.That(events.Select(e => e.Length == 0 ? 0 : e.Count), Is.EqualTo(new long[] { 2, 1, 2, 2, 1 }));
            Assert.That(MsRun.Events(tree, "RN", v).Select(e => e.Length), Is.EqualTo(new long[] { 1, 1 }));
            Assert.That(MsRun.Events(tree, "Y", v).Select(e => e.Length), Is.EqualTo(new long[] { 0 }), $"{v}: Y is not in the text and matches nothing");
        });
    }

    [Test]
    public void Convention03_NothingIsCaseFolded()
    {
        using EsaSuffixTree tree = MsRun.Memory("ACGT");
        ForEachVariant(tree, v =>
        {
            Assert.That(MsRun.Events(tree, "acgt", v).Select(e => e.Length), Is.EqualTo(new long[] { 0, 0, 0, 0 }), v.ToString());
            Assert.That(MsRun.Events(tree, "aCgT", v).Select(e => e.Length), Is.EqualTo(new long[] { 0, 1, 0, 1 }), v.ToString());
        });
        var sink = new MsStrandListSink([]);
        Assert.Throws<ArgumentException>(() => MatchingStatistics.Stream(tree, "acgt", StrandMode.Reverse, StrandAlphabet.Dna, ref sink), "a has no complement in the Dna alphabet");
    }

    [Test]
    public void Convention04_ALetterWithoutAComplement_IsRefusedByName_BeforeAnyMatching()
    {
        using EsaSuffixTree tree = MsRun.Memory("TTTACGT");
        const string query = "ACXAAA";
        foreach (StrandMode mode in new[] { StrandMode.Reverse, StrandMode.Both })
        {
            var sink = new MsStrandListSink([]);
            ArgumentException e = Assert.Throws<ArgumentException>(() => MatchingStatistics.Stream(tree, query, mode, StrandAlphabet.Dna, ref sink))!;
            Assert.That(e.Message, Does.Contain("'X'").And.Contain("U+0058").And.Contain("index 2").And.Contain("Dna"), mode.ToString());
            Assert.That(sink.List, Is.Empty, $"{mode}: no event before the refusal (the forward events of Both too)");
            // the message of the S3.2 and S3.3 members is the same text
            var matches = new StrandMatchListSink();
            ArgumentException reference = Assert.Throws<ArgumentException>(() => StrandSearch.FindMaximalExactMatches(tree, query, 1, mode, StrandAlphabet.Dna, ref matches))!;
            Assert.That(e.Message, Is.EqualTo(reference.Message), "the message equals the S3.3 strand member's");
        }

        var forward = new MsStrandListSink([]);
        MatchingStatistics.Stream(tree, query, StrandMode.Forward, StrandAlphabet.Dna, ref forward);
        Assert.That(forward.List, Has.Count.EqualTo(6), "Forward does not need the complement");
        var rna = new MsStrandListSink([]);
        Assert.Throws<ArgumentException>(() => MatchingStatistics.Stream(tree, "ACGT", StrandMode.Reverse, StrandAlphabet.Rna, ref rna), "T has no complement in Rna");
        MsStreamRefusal();
    }

    private static void MsStreamRefusal()
    {
        using EsaSuffixTree tree = MsRun.Memory("TTTACGT");
        using MatchingStatisticsStream stream = MatchingStatisticsStream.Create(tree, Strand.Reverse, StrandAlphabet.Dna);
        var sink = new MsListSink([]);
        ArgumentException e = Assert.Throws<ArgumentException>(() => stream.Feed("ACXAAA", ref sink))!;
        Assert.That(e.Message, Does.Contain("'X'").And.Contain("index 2"));
        Assert.That(sink.List, Is.Empty);
    }

    [Test]
    public void Convention05_FillIntoASpanThatIsTooShort_IsRefusedByName_BeforeAnyMatching()
    {
        using EsaSuffixTree tree = MsRun.Memory("banana");
        var ints = new int[6];
        ArgumentException e = Assert.Throws<ArgumentException>(() => MatchingStatistics.Fill(tree, "bandana", ints))!;
        Assert.That(e.Message, Does.Contain("7").And.Contain("6"), "it names the query length and the span length");
        Assert.That(ints, Is.All.Zero, "nothing was written");
        var longs = new long[7];
        var counts = new long[6];
        Assert.Throws<ArgumentException>(() => MatchingStatistics.Fill(tree, "bandana", Strand.Forward, null, longs, counts));
        Assert.Throws<ArgumentException>(() => MatchingStatistics.Fill(tree, "bandana", Strand.Forward, null, new long[6], new long[7]));
        Assert.That(longs, Is.All.Zero);
        var exact = new int[7];
        Assert.DoesNotThrow(() => MatchingStatistics.Fill(tree, "bandana", exact));
        var longer = new int[9];
        Assert.DoesNotThrow(() => MatchingStatistics.Fill(tree, "bandana", longer), "a longer span is allowed: the first values are written");
        Assert.That(longer[7], Is.Zero);
    }

    [Test]
    public void Convention06_AStreamUsedAfterFinishOrDispose_IsRefused()
    {
        using EsaSuffixTree tree = MsRun.Memory("banana");
        var sink = new MsListSink([]);
        using (MatchingStatisticsStream finished = MatchingStatisticsStream.Create(tree))
        {
            finished.Feed("ban", ref sink);
            finished.Finish(ref sink);
            Assert.Throws<InvalidOperationException>(() => finished.Feed("a", ref sink), "Feed after Finish");
            Assert.Throws<InvalidOperationException>(() => finished.Finish(ref sink), "Finish twice");
        }

        MatchingStatisticsStream disposed = MatchingStatisticsStream.Create(tree);
        disposed.Dispose();
        Assert.Throws<ObjectDisposedException>(() => disposed.Feed("a", ref sink), "Feed after Dispose");
        Assert.Throws<ObjectDisposedException>(() => disposed.Finish(ref sink), "Finish after Dispose");
        Assert.DoesNotThrow(disposed.Dispose, "Dispose is idempotent");
    }

    [Test]
    public void Convention07_ADisposedTree_IsRefused()
    {
        EsaSuffixTree tree = MsRun.Memory("banana");
        MatchingStatisticsStream stream = MatchingStatisticsStream.Create(tree);
        tree.Dispose();
        var sink = new MsListSink([]);
        Assert.Throws<ObjectDisposedException>(() => MatchingStatistics.Stream(tree, "ban", ref sink));
        Assert.Throws<ObjectDisposedException>(() => MatchingStatistics.Fill(tree, "ban", new int[3]));
        Assert.Throws<ObjectDisposedException>(() => MatchingStatistics.Locate(tree, 1, 2, 0, new long[2]));
        Assert.Throws<ObjectDisposedException>(() => MatchingStatisticsStream.Create(tree));
        Assert.Throws<ObjectDisposedException>(() => stream.Feed("ban", ref sink));
        stream.Dispose();
    }

    [Test]
    public void Convention08_TheQueryOffsetOfAStream_IsAddedToEveryQueryStart()
    {
        using EsaSuffixTree tree = MsRun.Memory("banana");
        List<MsEvent> plain = MsRun.Events(tree, "bandana", MsVariant.Public);
        List<MsEvent> shifted = MsRun.Chunked(tree, "bandana", 3, Strand.Forward, null, 1_000_000_000_000);
        Assert.That(shifted.Select(e => e.QueryStart), Is.EqualTo(plain.Select(e => e.QueryStart + 1_000_000_000_000)), "the offset is a long and is added to every start");
        Assert.That(shifted.Select(e => (e.Length, e.Lo, e.Hi)), Is.EqualTo(plain.Select(e => (e.Length, e.Lo, e.Hi))));
        Assert.Throws<ArgumentOutOfRangeException>(() => MatchingStatisticsStream.Create(tree, Strand.Forward, null, -1));
    }

    [Test]
    public void Convention09_AnUndefinedStrandModeOrStrand_IsRefused()
    {
        using EsaSuffixTree tree = MsRun.Memory("ACGT");
        var sink = new MsStrandListSink([]);
        Assert.Throws<ArgumentOutOfRangeException>(() => MatchingStatistics.Stream(tree, "ACG", (StrandMode)7, StrandAlphabet.Dna, ref sink));
        Assert.Throws<ArgumentOutOfRangeException>(() => MatchingStatistics.Fill(tree, "ACG", (Strand)5, StrandAlphabet.Dna, new long[3], new long[3]));
        Assert.Throws<ArgumentOutOfRangeException>(() => MatchingStatisticsStream.Create(tree, (Strand)5, StrandAlphabet.Dna));
        Assert.That(sink.List, Is.Empty);
    }

    [Test]
    public void Convention10_TheOrderOfBoth_IsTheForwardEventsThenTheReverseEvents()
    {
        using EsaSuffixTree tree = MsRun.Memory("TTTACGT");
        var sink = new MsStrandListSink([]);
        MatchingStatistics.Stream(tree, "ACGAAA", StrandMode.Both, StrandAlphabet.Dna, ref sink);
        Assert.That(sink.List.Select(e => e.Strand), Is.EqualTo(Enumerable.Repeat(Strand.Forward, 6).Concat(Enumerable.Repeat(Strand.Reverse, 6))));
        Assert.That(sink.List.Select(e => e.QueryStart), Is.EqualTo(Enumerable.Range(0, 6).Concat(Enumerable.Range(0, 6)).Select(i => (long)i)), "each strand ascending");
    }

    /// <summary>The worked example of DEFINITIONS.md: <c>T = TTTACGT</c>, <c>Q = ACGAAA</c>, <c>rc(Q) = TTTCGT</c>: the reverse events are over rc(Q), with the forward coordinate <c>L - (q' + len)</c>.</summary>
    [Test]
    public void Convention11_TheReverseCoordinate_IsTheForwardCoordinateOfTheMatch()
    {
        using EsaSuffixTree tree = MsRun.Memory("TTTACGT");
        var sink = new MsStrandListSink([]);
        MatchingStatistics.Stream(tree, "ACGAAA", StrandMode.Reverse, StrandAlphabet.Dna, ref sink);
        Assert.That(sink.List.Select(e => e.Length), Is.EqualTo(new long[] { 3, 2, 1, 3, 2, 1 }));
        Assert.That(sink.List.Select(e => e.Count), Is.EqualTo(new long[] { 1, 2, 4, 1, 1, 4 }));
        Assert.That(sink.List.Select(e => e.QueryStart), Is.EqualTo(new long[] { 0, 1, 2, 3, 4, 5 }), "the query coordinate is on the strand searched");
        Assert.That(sink.List.Select(e => e.ForwardQueryStart), Is.EqualTo(new long[] { 3, 3, 3, 0, 0, 0 }), "L - (q' + len)");
        Assert.That(sink.List.All(e => e.Strand == Strand.Reverse));

        using EsaSuffixTree nothing = MsRun.Memory("GGGG");
        var empty = new MsStrandListSink([]);
        MatchingStatistics.Stream(nothing, "ATG", StrandMode.Reverse, StrandAlphabet.Dna, ref empty);
        Assert.That(empty.List.Select(e => (e.Length, e.QueryStart, e.ForwardQueryStart)), Is.EqualTo(new[] { (0L, 0L, 3L), (0L, 1L, 2L), (0L, 2L, 1L) }), "an empty match at q' has the forward coordinate L - q'");
    }

    [Test]
    public void Convention12_ANullTreeOrAlphabet_IsRefused()
    {
        var sink = new MsListSink([]);
        var strands = new MsStrandListSink([]);
        Assert.Throws<ArgumentNullException>(() => MatchingStatistics.Stream(null!, "a", ref sink));
        Assert.Throws<ArgumentNullException>(() => MatchingStatistics.Fill(null!, "a", new int[1]));
        Assert.Throws<ArgumentNullException>(() => MatchingStatistics.Locate(null!, 1, 1, 0, new long[1]));
        Assert.Throws<ArgumentNullException>(() => MatchingStatisticsStream.Create(null!));
        using EsaSuffixTree tree = MsRun.Memory("ACGT");
        Assert.Throws<ArgumentNullException>(() => MatchingStatistics.Stream(tree, "A", StrandMode.Both, null!, ref strands));
        Assert.Throws<ArgumentNullException>(() => MatchingStatisticsStream.Create(tree, Strand.Reverse, null));
        Assert.DoesNotThrow(() => MatchingStatisticsStream.Create(tree, Strand.Forward, null).Dispose(), "the forward strand needs no alphabet");
    }

    [Test]
    public void Convention13_Locate_PagesTheIntervalThroughTheSuffixArray()
    {
        using EsaSuffixTree tree = MsRun.Memory("banana");
        MsEvent a = MsRun.Events(tree, "ana", MsVariant.Public)[0];
        Assert.That(a.Count, Is.EqualTo(2));
        var all = new long[2];
        Assert.That(MatchingStatistics.Locate(tree, a.Lo, a.Hi, 0, all), Is.EqualTo(2));
        Assert.That(all.Order(), Is.EqualTo(new long[] { 1, 3 }));
        var page = new long[1];
        Assert.That(MatchingStatistics.Locate(tree, a.Lo, a.Hi, 1, page), Is.EqualTo(1));
        Assert.That(page[0], Is.EqualTo(all[1]), "the second page is the second entry");
        Assert.That(MatchingStatistics.Locate(tree, a.Lo, a.Hi, 2, page), Is.Zero, "a skip at the count writes nothing");
        Assert.That(MatchingStatistics.Locate(tree, a.Lo, a.Hi, 99, page), Is.Zero, "a skip beyond the count writes nothing");
        Assert.That(MatchingStatistics.Locate(tree, a.Lo, a.Hi, 0, Span<long>.Empty), Is.Zero, "an empty span writes nothing");
        Assert.Throws<ArgumentOutOfRangeException>(() => MatchingStatistics.Locate(tree, a.Lo, a.Hi, -1, page));
        Assert.Throws<ArgumentOutOfRangeException>(() => MatchingStatistics.Locate(tree, 0, 3, 0, page), "rank 0 is the empty suffix: it is no position");
        Assert.Throws<ArgumentOutOfRangeException>(() => MatchingStatistics.Locate(tree, 1, 7, 0, page), "a rank above n");
    }

    [Test]
    public void Convention14_ContainersAndMemory_GiveTheSameEvents()
    {
        foreach (string text in new[] { "banana", "ACGTACGTACGTNACGT", string.Concat(Enumerable.Repeat("ab", 40)) })
        {
            using EsaSuffixTree memory = MsRun.Memory(text);
            using EsaSuffixTree container = MsRun.Container(text)!;
            foreach (string query in new[] { text, text[1..], "xx" + text[..5], "bandana", "ACGTNNACGT" })
            {
                Assert.That(MsRun.Events(container, query, MsVariant.Public), Is.EqualTo(MsRun.Events(memory, query, MsVariant.Public)), $"{text} / {query}");
                Assert.That(MsRun.Events(container, query, MsVariant.Long), Is.EqualTo(MsRun.Events(memory, query, MsVariant.Long)), $"{text} / {query} (long views)");
            }
        }
    }
}

/// <summary>A sink for the strand members of S3.3 (a list), used to compare the text of a refusal.</summary>
internal struct StrandMatchListSink : IStrandMatchSink
{
    public readonly void Add(in ProductMatch match)
    {
    }
}
