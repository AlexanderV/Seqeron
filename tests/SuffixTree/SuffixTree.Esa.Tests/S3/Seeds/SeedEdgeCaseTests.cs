using SuffixTree.Esa.Tests.S3.Ms;

namespace SuffixTree.Esa.Tests.S3.Seeds;

/// <summary>S3.5, rows R8 and R16: the conventions and edge cases of the seed finder, each with a test that names it and a worked example.</summary>
[TestFixture]
public class SeedEdgeCaseTests
{
    private static EsaSuffixTree Tree(string text) => MsRun.Memory(text);

    private static (long, long, long)[] Triples(List<Seed> seeds) => [.. seeds.Select(s => (s.QueryStart, s.Length, s.Count))];

    [Test]
    public void Convention01_TheEmptyQuery_AndTheEmptyText_GiveNoSeed()
    {
        using EsaSuffixTree tree = Tree("banana");
        using EsaSuffixTree empty = Tree(string.Empty);
        Assert.That(SeedRun.Find(tree, string.Empty, new SeedOptions(1)), Is.Empty);
        Assert.That(SeedRun.Find(empty, "banana", new SeedOptions(1)), Is.Empty);
        Assert.That(SeedRun.Find(empty, string.Empty, new SeedOptions(1) { ReseedFactor = 1.5 }), Is.Empty);
        Assert.That(SeedRun.Chunked(tree, string.Empty, new SeedOptions(1), 4), Is.Empty);
    }

    [Test]
    public void Convention02_AQueryLongerThanTheText_IsAllowed()
    {
        using EsaSuffixTree tree = Tree("ab");
        List<Seed> seeds = SeedRun.Find(tree, "ababab", new SeedOptions(2));
        Assert.That(Triples(seeds), Is.EqualTo(new[] { (0L, 2L, 1L), (2L, 2L, 1L), (4L, 2L, 1L) }));
    }

    [Test]
    public void Convention03_AMinimumLengthOfZeroOrBelow_IsRefusedByName()
    {
        foreach (long min in new long[] { 0, -1, long.MinValue })
        {
            var error = Assert.Throws<ArgumentOutOfRangeException>(() => _ = new SeedOptions(min));
            Assert.That(error!.ParamName, Is.EqualTo("minLength"), "the constructor names its own parameter (the argument the caller passed), not the property that stores it");
        }

        var again = Assert.Throws<ArgumentOutOfRangeException>(() => _ = new SeedOptions(5) with { MinLength = 0 });
        Assert.That(again!.ParamName, Is.EqualTo("MinLength"));
        Assert.That(new SeedOptions(1).MinLength, Is.EqualTo(1));
    }

    [Test]
    public void Convention04_OptionValuesOutOfRange_AreRefusedByName()
    {
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => _ = new SeedOptions(1) { MinOccurrences = 0 })!.ParamName, Is.EqualTo("MinOccurrences"));
        Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => _ = new SeedOptions(1) { MaxOccurrences = -1 })!.ParamName, Is.EqualTo("MaxOccurrences"));
        foreach (double factor in new[] { -0.1, double.NaN, double.PositiveInfinity, double.NegativeInfinity })
        {
            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => _ = new SeedOptions(1) { ReseedFactor = factor })!.ParamName, Is.EqualTo("ReseedFactor"), $"factor {factor}");
        }

        var options = new SeedOptions(7);
        Assert.That((options.MinLength, options.MinOccurrences, options.MaxOccurrences, options.ReseedFactor), Is.EqualTo((7L, 1L, long.MaxValue, 0.0)), "the defaults: one occurrence, no maximum, no re-seeding");
        Assert.That(new SeedOptions(1) { MaxOccurrences = 0 }.MaxOccurrences, Is.Zero, "0 asks for counts only");
    }

    [Test]
    public void Convention05_AMinimumOccurrencesAboveTheMaximum_GivesEverySeedWithoutPositions()
    {
        using EsaSuffixTree tree = Tree("aaaaaa");
        List<Seed> seeds = SeedRun.Find(tree, "aaaa", new SeedOptions(1) { MinOccurrences = 3, MaxOccurrences = 2 });
        Assert.That(Triples(seeds), Is.EqualTo(new[] { (0L, 4L, 3L) }));
        Assert.That(seeds.All(s => !s.HasPositions && s.Lo == 0 && s.Hi == -1), Is.True);
        var positions = new long[8];
        Assert.That(MatchingStatistics.Locate(tree, seeds[0].Lo, seeds[0].Hi, 0, positions), Is.Zero);
    }

    [Test]
    public void Convention06_ASeedOfExactlyTheMinimumLength_IsReported_OneShorterIsNot()
    {
        using EsaSuffixTree tree = Tree("abcdefg");
        Assert.That(Triples(SeedRun.Find(tree, "bcdZ", new SeedOptions(3))), Is.EqualTo(new[] { (0L, 3L, 1L) }));
        Assert.That(SeedRun.Find(tree, "bcdZ", new SeedOptions(4)), Is.Empty);
    }

    [Test]
    public void Convention07_ASeedOfExactlyTheMinimumOccurrences_IsReported()
    {
        // "abc" occurs twice, "abcd" once: with two occurrences the seed is the three letters, with one it is the four
        using EsaSuffixTree tree = Tree("abcdXabcY");
        Assert.That(Triples(SeedRun.Find(tree, "abcd", new SeedOptions(1))), Is.EqualTo(new[] { (0L, 4L, 1L) }));
        Assert.That(Triples(SeedRun.Find(tree, "abcd", new SeedOptions(1) { MinOccurrences = 2 })), Is.EqualTo(new[] { (0L, 3L, 2L) }));
        Assert.That(Triples(SeedRun.Find(tree, "abcd", new SeedOptions(1) { MinOccurrences = 3 })), Is.Empty);
    }

    [Test]
    public void Convention08_AtExactlyTheMaximumOccurrences_PositionsAreGiven_OneAboveTheyAreNot()
    {
        using EsaSuffixTree tree = Tree("xaXxaXxaX");
        Seed at = SeedRun.Find(tree, "xaX", new SeedOptions(3) { MaxOccurrences = 3 })[0];
        Seed above = SeedRun.Find(tree, "xaX", new SeedOptions(3) { MaxOccurrences = 2 })[0];
        Assert.That((at.Count, at.HasPositions, at.Hi - at.Lo + 1), Is.EqualTo((3L, true, 3L)));
        Assert.That((above.Count, above.HasPositions, above.Lo, above.Hi), Is.EqualTo((3L, false, 0L, -1L)));
    }

    [Test]
    public void Convention09_ASeedOfExactlyTheSplitLength_IsReseeded_OneShorterIsNot()
    {
        // MinLength 4 and factor 1.5: split length (int)(4 * 1.5 + .499) = 6. The query holds a unique word of 6 letters; the word of 5 letters that covers its middle occurs twice.
        using EsaSuffixTree tree = Tree("abcabcQQcabcQQ");
        var options = new SeedOptions(4) { ReseedFactor = 1.5 };
        List<Seed> six = SeedRun.Find(tree, "bcabcQ", options);
        Assert.That(Triples(six), Is.EqualTo(new[] { (0L, 6L, 1L), (1L, 5L, 2L) }));
        Assert.That(six.Select(s => s.IsReseed), Is.EqualTo(new[] { false, true }));
        List<Seed> five = SeedRun.Find(tree, "bcabc", options);
        Assert.That(Triples(five), Is.EqualTo(new[] { (0L, 5L, 1L) }), "5 letters are below the split length");
        Assert.That(five.Any(s => s.IsReseed), Is.False);
    }

    [Test]
    public void Convention10_ASeedOfTenOccurrences_IsReseeded_OneOfElevenIsNot()
    {
        // the word occurs 10 (then 11) times; its middle letters occur once more than that
        foreach ((int copies, bool reseeded) in new[] { (10, true), (11, false) })
        {
            string text = string.Concat(Enumerable.Range(0, copies).Select(i => "WabcdeZ" + (char)('A' + i))) + "bcd!";
            using EsaSuffixTree tree = Tree(text);
            List<Seed> seeds = SeedRun.Find(tree, "abcde", new SeedOptions(3) { ReseedFactor = 1.5 });
            Assert.That(seeds[0].Count, Is.EqualTo(copies));
            Assert.That(seeds.Any(s => s.IsReseed), Is.EqualTo(reseeded), $"{copies} occurrences");
            if (reseeded) Assert.That(Triples(seeds), Is.EqualTo(new[] { (0L, 5L, 10L), (1L, 3L, 11L) }));
        }

        Assert.That(SeedFinder.ReseedSplitWidth, Is.EqualTo(10));
    }

    [Test]
    public void Convention11_NAndTheIupacLetters_AreOrdinaryLetters()
    {
        using EsaSuffixTree tree = Tree("ACNGTRY");
        Assert.That(Triples(SeedRun.Find(tree, "NGTRY", new SeedOptions(1))), Is.EqualTo(new[] { (0L, 5L, 1L) }));
        Assert.That(Triples(SeedRun.Find(tree, "AAA", new SeedOptions(1))), Is.EqualTo(new[] { (0L, 1L, 1L), (1L, 1L, 1L), (2L, 1L, 1L) }));
        Assert.That(SeedRun.Find(tree, "S", new SeedOptions(1)), Is.Empty, "S is not a wildcard for C or G");
    }

    [Test]
    public void Convention12_NothingIsCaseFolded()
    {
        using EsaSuffixTree tree = Tree("acgt");
        Assert.That(SeedRun.Find(tree, "ACGT", new SeedOptions(1)), Is.Empty);
        Assert.That(Triples(SeedRun.Find(tree, "Acg", new SeedOptions(1))), Is.EqualTo(new[] { (1L, 2L, 1L) }));
    }

    [Test]
    public void Convention13_ALetterWithoutAComplement_IsRefusedByNameBeforeAnyMatching()
    {
        using EsaSuffixTree tree = Tree("ACGTACGT");
        var options = new SeedOptions(2);
        var sink = new SeedListSink([]);
        string expected = "The letter 'X' (U+0058) at index 2 has no complement in the Dna alphabet.";
        foreach (StrandMode mode in new[] { StrandMode.Reverse, StrandMode.Both })
        {
            var error = Assert.Throws<ArgumentException>(() => new SeedFinder(tree, options).Find("ACXT", mode, StrandAlphabet.Dna, ref sink));
            Assert.That(error!.Message, Does.StartWith(expected));
        }

        Assert.That(sink.List, Is.Empty, "nothing was matched before the refusal");
        new SeedFinder(tree, options).Find("ACXT", StrandMode.Forward, StrandAlphabet.Dna, ref sink);
        Assert.That(sink.List, Is.Not.Empty, "the forward strand does not need the complement");

        // the stream of the reverse strand refuses the chunk that holds the letter before it walks it
        using SeedStream stream = SeedStream.Create(tree, options, Strand.Reverse, StrandAlphabet.Dna);
        var chunked = new SeedListSink([]);
        var refused = Assert.Throws<ArgumentException>(() => stream.Feed("ACXT", ref chunked));
        Assert.That(refused!.Message, Does.Contain("'X' (U+0058)"));
        Assert.That(chunked.List, Is.Empty);
        Assert.That(stream.Consumed, Is.Zero);
    }

    [Test]
    public void Convention14_ADisposedTreeOrStream_IsRefused()
    {
        EsaSuffixTree tree = Tree("banana");
        SeedStream stream = SeedStream.Create(tree, new SeedOptions(1));
        var finder = new SeedFinder(tree, new SeedOptions(1));
        tree.Dispose();
        var sink = new SeedListSink([]);
        Assert.Throws<ObjectDisposedException>(() => finder.Find("ana", ref sink));
        Assert.Throws<ObjectDisposedException>(() => finder.Find("ACA", StrandMode.Both, StrandAlphabet.Dna, ref sink));
        Assert.Throws<ObjectDisposedException>(() => _ = new SeedFinder(tree, new SeedOptions(1)));
        Assert.Throws<ObjectDisposedException>(() => SeedStream.Create(tree, new SeedOptions(1)));
        Assert.Throws<ObjectDisposedException>(() => stream.Feed("ana", ref sink));
        Assert.Throws<ObjectDisposedException>(() => stream.Finish(ref sink));
        using EsaSuffixTree other = Tree("banana");
        SeedStream disposed = SeedStream.Create(other, new SeedOptions(1));
        disposed.Dispose();
        disposed.Dispose();
        Assert.Throws<ObjectDisposedException>(() => disposed.Feed("ana", ref sink));
        Assert.Throws<ObjectDisposedException>(() => disposed.Finish(ref sink));
    }

    [Test]
    public void Convention15_AFeedOrFinishAfterFinish_IsRefused()
    {
        using EsaSuffixTree tree = Tree("banana");
        using SeedStream stream = SeedStream.Create(tree, new SeedOptions(1));
        var sink = new SeedListSink([]);
        stream.Feed("nan", ref sink);
        stream.Finish(ref sink);
        int seeds = sink.List.Count;
        Assert.Throws<InvalidOperationException>(() => stream.Feed("ana", ref sink));
        Assert.Throws<InvalidOperationException>(() => stream.Finish(ref sink));
        Assert.That(sink.List, Has.Count.EqualTo(seeds).And.Not.Empty);
    }

    [Test]
    public void Convention16_AnUndefinedStrandOrModeOrANullArgument_IsRefused()
    {
        using EsaSuffixTree tree = Tree("banana");
        var sink = new SeedListSink([]);
        var options = new SeedOptions(1);
        var finder = new SeedFinder(tree, options);
        Assert.That(finder.Options, Is.SameAs(options));
        Assert.Throws<ArgumentOutOfRangeException>(() => finder.Find("ana", (StrandMode)3, StrandAlphabet.Dna, ref sink));
        Assert.Throws<ArgumentOutOfRangeException>(() => SeedStream.Create(tree, options, (Strand)2));
        Assert.Throws<ArgumentOutOfRangeException>(() => SeedStream.Create(tree, options, queryOffset: -1));
        Assert.Throws<ArgumentNullException>(() => _ = new SeedFinder(null!, options));
        Assert.Throws<ArgumentNullException>(() => _ = new SeedFinder(tree, null!));
        Assert.Throws<ArgumentNullException>(() => finder.Find("ana", StrandMode.Forward, null!, ref sink));
        Assert.Throws<ArgumentNullException>(() => SeedStream.Create(null!, options));
        Assert.Throws<ArgumentNullException>(() => SeedStream.Create(tree, null!));
        Assert.Throws<ArgumentNullException>(() => SeedStream.Create(tree, options, Strand.Reverse));
    }

    [Test]
    public void Convention17_TheOrderOfBoth_IsForwardThenReverse_WithTheCoordinatesOfTheStrandSearched()
    {
        // text TTTACGT; the query ACGAAA: forward seed "ACG" at query 0; rc(query) = TTTCGT holds "TTT" and "CGT"
        using EsaSuffixTree tree = Tree("TTTACGT");
        var sink = new SeedListSink([]);
        new SeedFinder(tree, new SeedOptions(3)).Find("ACGAAA", StrandMode.Both, StrandAlphabet.Dna, ref sink);
        Assert.That(sink.List.Select(s => (s.Strand, s.QueryStart, s.Length, s.ForwardQueryStart(6))),
            Is.EqualTo(new[] { (Strand.Forward, 0L, 3L, 0L), (Strand.Reverse, 0L, 3L, 3L), (Strand.Reverse, 3L, 3L, 0L) }));
        var positions = new long[2];
        Seed reverse = sink.List[2];
        Assert.That(MatchingStatistics.Locate(tree, reverse.Lo, reverse.Hi, 0, positions), Is.EqualTo(1));
        Assert.That(positions[0], Is.EqualTo(4), "the text interval of a reverse seed is on the forward strand: CGT at 4");
    }

    [Test]
    public void Convention18_TheReseedsOfASeedComeAfterTheWalkHasPassedItsMiddle()
    {
        // the seeds "abcdef" at 0 and "bcdefgh" at 1 overlap; the first is re-seeded from the letter 3, the second from the letter 4, after the second seed was reported; both re-seeds are "bcdef", which occurs twice, and both are kept
        using EsaSuffixTree tree = Tree("abcdefXbcdefgh");
        List<Seed> seeds = SeedRun.Find(tree, "abcdefgh", new SeedOptions(4) { ReseedFactor = 1.5 });
        Assert.That(seeds.Select(s => (s.QueryStart, s.Length, s.Count, s.IsReseed)), Is.EqualTo(new[] { (0L, 6L, 1L, false), (1L, 7L, 1L, false), (1L, 5L, 2L, true), (1L, 5L, 2L, true) }));
    }

    [Test]
    public void Convention19_MoreThanMaxPendingReseeds_IsRefusedByName()
    {
        // a^L X against a^m with m > L: every start is a seed of length L that occurs once, so half the length of the seed of them await their middle at once
        const int length = (SeedFinder.MaxPendingReseeds * 2) + 10;
        using EsaSuffixTree tree = Tree(new string('a', length) + "X");
        string query = new('a', length + SeedFinder.MaxPendingReseeds + 10);
        var sink = new SeedSumSink();
        var finder = new SeedFinder(tree, new SeedOptions(1) { ReseedFactor = 1.5 });
        var error = Assert.Throws<NotSupportedException>(() => finder.Find(query, ref sink));
        Assert.That(error!.Message, Does.Contain(nameof(SeedFinder.MaxPendingReseeds)).And.Contain("ReseedFactor"));
        Assert.That(SeedFinder.MaxPendingReseeds, Is.EqualTo(1 << 16));
        var without = new SeedSumSink();
        new SeedFinder(tree, new SeedOptions(1)).Find(query, ref without);
        Assert.That(without.Seeds, Is.EqualTo(SeedFinder.MaxPendingReseeds + 11), "without re-seeding the same query is answered");
    }

    /// <summary>A sink is passed by reference and may hold values: the forward call, the strand call and both calls of a stream give it back with everything it received, the re-seeds included.</summary>
    [Test]
    public void Convention20_ASinkThatHoldsValues_GetsEverySeedBack()
    {
        using EsaSuffixTree tree = Tree("abcdefXbcdefgh");
        var options = new SeedOptions(4) { ReseedFactor = 1.5 };
        var finder = new SeedFinder(tree, options);
        var forward = new SeedSumSink();
        finder.Find("abcdefgh", ref forward);
        Assert.That((forward.Seeds, forward.SumLength, forward.SumCount), Is.EqualTo((4L, 23L, 6L)));
        var both = new SeedSumSink();
        finder.Find("abcdefgh", StrandMode.Forward, StrandAlphabet.Create(new Dictionary<char, char> { ['a'] = 'a', ['b'] = 'b', ['c'] = 'c', ['d'] = 'd', ['e'] = 'e', ['f'] = 'f', ['g'] = 'g', ['h'] = 'h' }), ref both);
        Assert.That((both.Seeds, both.SumLength, both.SumCount), Is.EqualTo((4L, 23L, 6L)));
        using SeedStream stream = SeedStream.Create(tree, options);
        var chunked = new SeedSumSink();
        stream.Feed("abcdefgh", ref chunked);
        long afterFeed = chunked.Seeds;
        stream.Finish(ref chunked);
        Assert.That(afterFeed, Is.GreaterThan(0).And.LessThan(4), "some seeds are decided by the chunk, the rest by Finish");
        Assert.That((chunked.Seeds, chunked.SumLength, chunked.SumCount), Is.EqualTo((4L, 23L, 6L)));
    }

    [Test]
    public void TheForwardQueryStart_OfAForwardSeed_IsTheQueryStart()
    {
        var forward = new Seed(Strand.Forward, 3, 4, 1, 1, 1, false);
        var reverse = new Seed(Strand.Reverse, 3, 4, 1, 1, 1, false);
        Assert.That(forward.ForwardQueryStart(100), Is.EqualTo(3));
        Assert.That(reverse.ForwardQueryStart(100), Is.EqualTo(93));
        Assert.That(new Seed(Strand.Forward, 0, 1, 2, 1, 2, false).HasPositions, Is.True);
        Assert.That(new Seed(Strand.Forward, 0, 1, 2, 0, -1, false).HasPositions, Is.False);
        Assert.That(new Seed(Strand.Forward, 0, 1, 1, 5, 5, false).HasPositions, Is.True);
    }
}
