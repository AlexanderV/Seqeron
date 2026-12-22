namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>
/// S3.3, registered row R15: how a chunk border is handled, and the proof. A <see cref="MatchStream"/> carries the whole state of the walk from one chunk to the next, so a match that crosses a border is found whole; a start whose
/// match touches the end of the chunk is undecided until the next chunk (or <c>Finish</c>) arrives; the symbols of a match in flight are read from the text, so the stream retains only the unread part of the chunk. The chunked
/// result equals the result of one call for every chunk size 1 .. 17 and for larger ones, for MEM, MUM, the anchors and the longest common substring, on both strands.
/// </summary>
[TestFixture]
public class WideChunkTests
{
    internal static readonly int[] Sizes = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 23, 64, 100, 1000, 4096];

    private static List<WideMatch> LcsExpected(EsaSuffixTree tree, string query)
    {
        (string s, long inText, long inOther) = WideMatching.LongestCommonSubstringInfo(tree, query.AsSpan());
        return s.Length == 0 ? [] : [new WideMatch(inText, inOther, s.Length)];
    }

    /// <summary>One case against one size on the forward strand, every kind.</summary>
    internal static void Forward(Tallies tallies, QueryCase c, EsaSuffixTree tree, int chunk, string where)
    {
        string label = $"{c} chunk={chunk} {where}";
        void Check(string definition, List<WideMatch> expected, List<WideMatch> actual)
        {
            Tally t = tallies.Of(definition);
            t.Count(1, 1, expected.Count);
            if (WideRun.Diff(expected, actual) is { } d) t.Differ($"{label}: {d}");
        }

        Check("chunked-mem", WideRun.Mem(tree, c.Query, c.MinLength, WideVariant.Public), WideRun.Stream(tree, MatchKind.MaximalExact, c.Query, c.MinLength, chunk));
        Check("chunked-mem-suffix-array-order", WideRun.Mem(tree, c.Query, c.MinLength, WideVariant.Public, MatchOrder.SuffixArray), WideRun.Stream(tree, MatchKind.MaximalExact, c.Query, c.MinLength, chunk, order: MatchOrder.SuffixArray));
        Check("chunked-mum-both", WideRun.Mum(tree, c.Query, c.MinLength, MumUniqueness.Both, WideVariant.Public), WideRun.Stream(tree, MatchKind.MaximalUnique, c.Query, c.MinLength, chunk));
        Check("chunked-mum-reference", WideRun.Mum(tree, c.Query, c.MinLength, MumUniqueness.Reference, WideVariant.Public), WideRun.Stream(tree, MatchKind.MaximalUnique, c.Query, c.MinLength, chunk, MumUniqueness.Reference));
        Check("chunked-anchors", WideRun.Anchors(tree, c.Query, c.MinLength, WideVariant.Public), WideRun.Stream(tree, MatchKind.Anchors, c.Query, c.MinLength, chunk));
        Check("chunked-lcs", LcsExpected(tree, c.Query), WideRun.Stream(tree, MatchKind.LongestCommonSubstring, c.Query, 1, chunk));
    }

    /// <summary>One case against one size on the reverse strand (the chunks are fed from the last to the first): the same as one call over the reverse complement of the query.</summary>
    internal static void Reverse(Tallies tallies, StrandCase c, EsaSuffixTree tree, int chunk, string where)
    {
        string rc = StrandAlphabet.Dna.ReverseComplement(c.Query);
        string label = $"{c} chunk={chunk} {where}";
        void Check(string definition, List<WideMatch> expected, List<WideMatch> actual)
        {
            Tally t = tallies.Of(definition);
            t.Count(1, 1, expected.Count);
            if (WideRun.Diff(expected, actual) is { } d) t.Differ($"{label}: {d}");
        }

        Check("chunked-reverse-mem", WideRun.Mem(tree, rc, c.MinLength, WideVariant.Public), WideRun.Stream(tree, MatchKind.MaximalExact, c.Query, c.MinLength, chunk, strand: Strand.Reverse, alphabet: StrandAlphabet.Dna));
        Check("chunked-reverse-mum-both", WideRun.Mum(tree, rc, c.MinLength, MumUniqueness.Both, WideVariant.Public), WideRun.Stream(tree, MatchKind.MaximalUnique, c.Query, c.MinLength, chunk, strand: Strand.Reverse, alphabet: StrandAlphabet.Dna));
        Check("chunked-reverse-anchors", WideRun.Anchors(tree, rc, c.MinLength, WideVariant.Public), WideRun.Stream(tree, MatchKind.Anchors, c.Query, c.MinLength, chunk, strand: Strand.Reverse, alphabet: StrandAlphabet.Dna));
    }

    [Test]
    public void ChunkedQuery_EqualsOneCall()
    {
        var tallies = new Tallies();
        int cases = 0;
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, 640, 80, 70))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            cases++;
            foreach (int size in Sizes) Forward(tallies, c, tree, size, "memory");
        }

        foreach (QueryCase c in S3Cases.LargerCases(S3Seeds.Default, 12))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            foreach (int size in Sizes) Forward(tallies, c, tree, size, "larger");
        }

        int reverseCases = 0;
        foreach (StrandCase c in WideChecks.StrandCases(false, S3Seeds.Default, 640))
        {
            if (c.Query.Any(ch => !StrandAlphabet.Dna.TryComplement(ch, out _)) || c.Text.Length == 0) continue;
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            reverseCases++;
            foreach (int size in Sizes) Reverse(tallies, c, tree, size, "memory");
        }

        tallies.Report("default", "memory");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(cases, Is.GreaterThanOrEqualTo(600));
        Assert.That(reverseCases, Is.GreaterThanOrEqualTo(300));
        Assert.That(tallies.Of("chunked-mem").Cases, Is.GreaterThanOrEqualTo(600L * Sizes.Length));
    }

    [Test]
    public void ChunkedQuery_OverAContainer_EqualsOneCall()
    {
        var tallies = new Tallies();
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, 120, 80, 70))
        {
            using EsaSuffixTree? file = WideRun.Container(c.Text);
            if (file is null) continue;
            foreach (int size in new[] { 1, 3, 7, 16, 100 }) Forward(tallies, c, file, size, "container");
        }

        tallies.Report("default", "container");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
    }

    [TestCase("a", 3000, 7)]
    [TestCase("ab", 1500, 11)]
    [TestCase("aab", 1000, 1)]
    public void TheRetainedWindow_IsBoundedByTheChunk_WhateverTheLengthOfTheMatchInFlight(string unit, int repeats, int chunk)
    {
        string text = string.Concat(Enumerable.Repeat(unit, repeats));
        using EsaSuffixTree tree = WideRun.Memory(text);
        foreach (MatchKind kind in new[] { MatchKind.MaximalExact, MatchKind.MaximalUnique, MatchKind.Anchors, MatchKind.LongestCommonSubstring })
        {
            var retained = new long[1];
            List<WideMatch> got = WideRun.Stream(tree, kind, text, 5, chunk, MumUniqueness.Reference, retained: retained);
            Assert.That(retained[0], Is.LessThanOrEqualTo(chunk + 2), $"{kind}: the symbols retained after a chunk, the whole text being one match in flight");
            Assert.That(got, Is.Not.Empty, kind.ToString());
        }

        List<WideMatch> one = WideRun.Mem(tree, text, 5, WideVariant.Public);
        Assert.That(WideRun.Diff(one, WideRun.Stream(tree, MatchKind.MaximalExact, text, 5, chunk)), Is.Null);
    }

    [Test]
    public void TheQueryOffset_IsAddedToEveryQueryPosition_AboveTwoToThe32()
    {
        const long offset = (1L << 33) + 5;
        var tallies = new Tallies();
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, 400, 80, 70))
        {
            using EsaSuffixTree tree = WideRun.Memory(c.Text);
            foreach (int size in new[] { 1, 5, 64 })
            {
                foreach ((MatchKind kind, string name) in new[] { (MatchKind.MaximalExact, "mem"), (MatchKind.MaximalUnique, "mum"), (MatchKind.Anchors, "anchors") })
                {
                    List<WideMatch> expected = kind switch
                    {
                        MatchKind.MaximalExact => WideRun.Mem(tree, c.Query, c.MinLength, WideVariant.Public),
                        MatchKind.MaximalUnique => WideRun.Mum(tree, c.Query, c.MinLength, MumUniqueness.Reference, WideVariant.Public),
                        _ => WideRun.Anchors(tree, c.Query, c.MinLength, WideVariant.Public),
                    };
                    List<WideMatch> shifted = [.. expected.Select(m => m with { PositionInQuery = m.PositionInQuery + offset })];
                    Tally t = tallies.Of("query-offset-" + name);
                    t.Count(1, 1, expected.Count);
                    if (WideRun.Diff(shifted, WideRun.Stream(tree, kind, c.Query, c.MinLength, size, MumUniqueness.Reference, queryOffset: offset)) is { } d) t.Differ($"{c} chunk={size}: {d}");
                }
            }
        }

        tallies.Report("default", "memory");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
    }

    [Test]
    public void AStreamIsFinished_Once_AndRefusesChunksAfterwards_AndAfterTheDisposeOfItsTree()
    {
        using EsaSuffixTree tree = WideRun.Memory("ACGTACGTAC");
        var sink = new ListSink([]);
        MatchStream stream = MatchStream.Create(tree, MatchKind.MaximalExact, 3);
        stream.Feed("ACGT".AsSpan(), ref sink);
        stream.Feed([], ref sink);
        stream.Feed("ACG".AsSpan(), ref sink);
        Assert.That(stream.Consumed, Is.EqualTo(7));
        stream.Finish(ref sink);
        Assert.Throws<InvalidOperationException>(() =>
        {
            var again = new ListSink([]);
            stream.Feed("A".AsSpan(), ref again);
        });
        Assert.Throws<InvalidOperationException>(() =>
        {
            var again = new ListSink([]);
            stream.Finish(ref again);
        });
        stream.Dispose();
        stream.Dispose();
        Assert.That(WideRun.Diff(WideRun.Mem(tree, "ACGTACG", 3, WideVariant.Public), sink.List), Is.Null);

        EsaSuffixTree other = WideRun.Memory("ACGTACGTAC");
        MatchStream second = MatchStream.Create(other, MatchKind.Anchors, 3);
        other.Dispose();
        Assert.Throws<ObjectDisposedException>(() =>
        {
            var again = new ListSink([]);
            second.Feed("ACGT".AsSpan(), ref again);
        });
        second.Dispose();
    }
}
