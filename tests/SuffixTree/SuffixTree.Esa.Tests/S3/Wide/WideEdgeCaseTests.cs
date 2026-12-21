using ProductMatch = SuffixTree.Esa.StrandMatch;

namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>S3.3, registered row R14: the conventions and the edge cases of the 64-bit copies, each named, each with its worked example, over the three instantiations.</summary>
[TestFixture]
public class WideEdgeCaseTests
{
    private const string Text = "ACGTACGTTGCAACGT";

    [Test]
    public void Convention01_TheEmptyQuery_HasNoMatch_OnEveryOperationAndInstantiation()
    {
        using EsaSuffixTree tree = WideRun.Memory(Text);
        foreach (WideVariant v in WideRun.Variants)
        {
            Assert.That(WideRun.Mem(tree, [], 1, v), Is.Empty, $"MEM {v}");
            Assert.That(WideRun.Mum(tree, [], 1, MumUniqueness.Both, v), Is.Empty, $"MUM {v}");
            Assert.That(WideRun.Anchors(tree, [], 1, v), Is.Empty, $"anchors {v}");
            Assert.That(WideRun.Lcs(tree, [], v).First.Length, Is.Zero, $"LCS {v}");
        }

        Assert.That(WideMatching.LongestCommonSubstringInfo(tree, []), Is.EqualTo((string.Empty, -1L, -1L)));
        Assert.That(WideMatching.FindAllLongestCommonSubstrings(tree, []).Substring, Is.Empty);
        Assert.That(WideMatching.FindAllDistinctLongestCommonSubstrings(tree, []), Is.Empty);
    }

    [Test]
    public void Convention02_AQueryShorterThanTheMinimum_HasNoMatch()
    {
        using EsaSuffixTree tree = WideRun.Memory(Text);
        foreach (WideVariant v in WideRun.Variants)
        {
            Assert.That(WideRun.Mem(tree, "ACG", 4, v), Is.Empty);
            Assert.That(WideRun.Mum(tree, "ACG", 4, MumUniqueness.Reference, v), Is.Empty);
            Assert.That(WideRun.Anchors(tree, "ACG", 4, v), Is.Empty);
        }
    }

    [Test]
    public void Convention03_AMinimumBelowOne_IsRefused_ForMemAndMum_AndTheAnchorsAnswerEmptyAsTheIntCodeDoes()
    {
        using EsaSuffixTree tree = WideRun.Memory(Text);
        var sink = new ListSink([]);
        Assert.Throws<ArgumentOutOfRangeException>(() => { var s = new ListSink([]); WideMatching.FindMaximalExactMatches(tree, Text, 0, ref s); });
        Assert.Throws<ArgumentOutOfRangeException>(() => { var s = new ListSink([]); WideMatching.FindMaximalUniqueMatches(tree, Text, -3, MumUniqueness.Both, ref s); });
        Assert.Throws<ArgumentOutOfRangeException>(() => WideMatching.FindMaximalExactMatchesToList(tree, Text, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => MatchStream.Create(tree, MatchKind.MaximalExact, 0));
        WideMatching.FindExactMatchAnchors(tree, Text, 0, ref sink);
        Assert.That(sink.List, Is.Empty);
        Assert.That(tree.FindExactMatchAnchors(Text, 0), Is.Empty, "the int code");
        Assert.Throws<ArgumentOutOfRangeException>(() => tree.FindMaximalExactMatches(Text, 0), "the int code");
    }

    [Test]
    public void Convention04_AnUndefinedEnumValue_IsRefusedByName()
    {
        using EsaSuffixTree tree = WideRun.Memory(Text);
        var sink = new ListSink([]);
        var e1 = Assert.Throws<ArgumentOutOfRangeException>(() => { var s = new ListSink([]); WideMatching.FindMaximalUniqueMatches(tree, Text, 3, (MumUniqueness)7, ref s); });
        Assert.That(e1!.ParamName, Is.EqualTo("uniqueness"));
        var e2 = Assert.Throws<ArgumentOutOfRangeException>(() => { var s = new ListSink([]); WideMatching.FindMaximalExactMatches(tree, Text, 3, ref s, (MatchOrder)5); });
        Assert.That(e2!.ParamName, Is.EqualTo("order"));
        var e3 = Assert.Throws<ArgumentOutOfRangeException>(() => MatchStream.Create(tree, (MatchKind)9, 3));
        Assert.That(e3!.ParamName, Is.EqualTo("kind"));
        Assert.Throws<ArgumentOutOfRangeException>(() => MatchStream.Create(tree, MatchKind.MaximalUnique, 3, (MumUniqueness)4));
        Assert.Throws<ArgumentOutOfRangeException>(() => tree.FindMaximalExactMatchesToList(Text.AsSpan(), 3, (StrandMode)8, StrandAlphabet.Dna));
        Assert.Throws<ArgumentOutOfRangeException>(() => MatchStream.Create(tree, MatchKind.MaximalExact, 3, strand: (Strand)3, alphabet: StrandAlphabet.Dna));
        Assert.That(sink.List, Is.Empty);
    }

    [Test]
    public void Convention05_ANullTree_IsRefused()
    {
        Assert.Throws<ArgumentNullException>(() => { var s = new ListSink([]); WideMatching.FindMaximalExactMatches(null!, Text, 3, ref s); });
        Assert.Throws<ArgumentNullException>(() => WideMatching.LongestCommonSubstring(null!, Text));
        Assert.Throws<ArgumentNullException>(() => MatchStream.Create(null!, MatchKind.Anchors, 3));
        using EsaSuffixTree tree = WideRun.Memory(Text);
        Assert.Throws<ArgumentNullException>(() => tree.FindMaximalExactMatchesToList(Text.AsSpan(), 3, StrandMode.Both, null!));
        Assert.Throws<ArgumentNullException>(() => MatchStream.Create(tree, MatchKind.MaximalExact, 3, strand: Strand.Reverse, alphabet: null));
    }

    [Test]
    public void Convention06_ADisposedTree_IsObjectDisposed_InMemoryAndOverAContainer()
    {
        foreach (bool container in new[] { false, true })
        {
            EsaSuffixTree tree = container ? WideRun.Container(Text)! : WideRun.Memory(Text);
            tree.Dispose();
            Assert.Throws<ObjectDisposedException>(() => { var s = new ListSink([]); WideMatching.FindMaximalExactMatches(tree, Text, 3, ref s); });
            Assert.Throws<ObjectDisposedException>(() => { var s = new ListSink([]); WideMatching.FindMaximalUniqueMatches(tree, Text, 3, MumUniqueness.Both, ref s); });
            Assert.Throws<ObjectDisposedException>(() => { var s = new ListSink([]); WideMatching.FindExactMatchAnchors(tree, Text, 3, ref s); });
            Assert.Throws<ObjectDisposedException>(() => WideMatching.LongestCommonSubstringInfo(tree, Text));
            Assert.Throws<ObjectDisposedException>(() => tree.FindMaximalExactMatchesToList(Text.AsSpan(), 3, StrandMode.Both, StrandAlphabet.Dna));
        }
    }

    [Test]
    public void Convention07_TheEmptyText_HasNoMatch()
    {
        using EsaSuffixTree tree = WideRun.Memory(string.Empty);
        foreach (WideVariant v in WideRun.Variants)
        {
            Assert.That(WideRun.Mem(tree, "ACGT", 1, v), Is.Empty);
            Assert.That(WideRun.Mum(tree, "ACGT", 1, MumUniqueness.Both, v), Is.Empty);
            Assert.That(WideRun.Anchors(tree, "ACGT", 1, v), Is.Empty);
        }

        Assert.That(WideMatching.LongestCommonSubstringInfo(tree, "ACGT"), Is.EqualTo((string.Empty, -1L, -1L)));
    }

    [Test]
    public void Convention08_ALetterWithoutAComplement_IsRefusedByName_BeforeAnyMatching_WithTheMessageOfTheS32Members_AndForwardNeedsNone()
    {
        using EsaSuffixTree tree = WideRun.Memory("ACGTXACGT");
        Assert.That(tree.FindMaximalExactMatchesToList("ACGTX".AsSpan(), 3, StrandMode.Forward, StrandAlphabet.Dna), Is.Not.Empty);
        foreach (StrandMode mode in new[] { StrandMode.Reverse, StrandMode.Both })
        {
            var ours = Assert.Throws<ArgumentException>(() => tree.FindMaximalExactMatchesToList("ACGTX".AsSpan(), 3, mode, StrandAlphabet.Dna));
            var theirs = Assert.Throws<ArgumentException>(() => tree.FindMaximalExactMatches("ACGTX", 3, mode, StrandAlphabet.Dna));
            Assert.That(ours!.Message, Does.Contain("'X'").And.Contain("U+0058").And.Contain("index 4"));
            Assert.That(WideChecks.WithoutParameter(ours.Message), Is.EqualTo(WideChecks.WithoutParameter(theirs!.Message)));
            var refused = new StrandListSink([]);
            Assert.Throws<ArgumentException>(() => { var s = new StrandListSink([]); tree.FindMaximalUniqueMatches("aCGT".AsSpan(), 2, mode, StrandAlphabet.Dna, MumUniqueness.Both, ref s); });
            Assert.That(refused.List, Is.Empty);
        }

        Assert.Throws<ArgumentException>(() =>
        {
            var s = new ListSink([]);
            using MatchStream stream = MatchStream.Create(tree, MatchKind.MaximalExact, 3, strand: Strand.Reverse, alphabet: StrandAlphabet.Dna);
            stream.Feed("ACX".AsSpan(), ref s);
        });
    }

    [Test]
    public void Convention09_NAndTheIupacLetters_AreOrdinaryLetters_ComplementedByTheTable()
    {
        using EsaSuffixTree tree = WideRun.Memory("ACNNGTRYAC");
        IReadOnlyList<ProductMatch> both = tree.FindMaximalExactMatchesToList("ACNNGT".AsSpan(), 3, StrandMode.Both, StrandAlphabet.Dna);
        Assert.That(both.Where(m => m.Strand == Strand.Forward).Select(m => (m.TextStart, m.QueryStart, m.Length)), Is.EqualTo(new[] { (0L, 0L, 6) }), "N matches N and nothing else");
        Assert.That(tree.FindMaximalExactMatchesToList("ACNNGT".AsSpan(), 3, StrandMode.Both, StrandAlphabet.Dna).SequenceEqual(tree.FindMaximalExactMatches("ACNNGT", 3, StrandMode.Both, StrandAlphabet.Dna)));
        Assert.That(tree.FindMaximalExactMatchesToList("RYAC".AsSpan(), 3, StrandMode.Forward, StrandAlphabet.Dna).Select(m => m.Length), Is.EqualTo(new[] { 4 }), "R is not A or G");
    }

    [Test]
    public void Convention10_NothingIsCaseFolded()
    {
        using EsaSuffixTree tree = WideRun.Memory("ACGTACGT");
        Assert.That(WideRun.Mem(tree, "acgt", 1, WideVariant.Public), Is.Empty);
        Assert.Throws<ArgumentException>(() => tree.FindMaximalExactMatchesToList("acgt".AsSpan(), 1, StrandMode.Reverse, StrandAlphabet.Dna), "a has no complement in Dna");
        Assert.Throws<ArgumentException>(() => tree.FindMaximalExactMatchesToList("ACGT".AsSpan(), 1, StrandMode.Reverse, StrandAlphabet.Rna), "T has no complement in Rna");
    }

    [Test]
    public void Convention11_TheOrderOfBoth_IsTheForwardMatchesThenTheReverseOnes_EachInTheOrderOfTheWalk()
    {
        using EsaSuffixTree tree = WideRun.Memory("CCAACCCGTTGGAC");
        IReadOnlyList<ProductMatch> both = tree.FindMaximalExactMatchesToList("AACGTT".AsSpan(), 3, StrandMode.Both, StrandAlphabet.Dna);
        int firstReverse = both.ToList().FindIndex(m => m.Strand == Strand.Reverse);
        Assert.That(firstReverse, Is.GreaterThan(0));
        Assert.That(both.Skip(firstReverse).All(m => m.Strand == Strand.Reverse));
        Assert.That(both.Take(firstReverse).Select(m => (m.QueryStart, m.TextStart)), Is.Ordered);
        Assert.That(both.Skip(firstReverse).Select(m => (m.QueryStart, m.TextStart)), Is.Ordered);
    }

    [Test]
    public void Convention12_TheReverseCoordinate_IsTheQueryLengthMinusTheStartOnTheReverseStrandPlusTheLength()
    {
        // Q = AACAACGTT: rc(Q) = AACGTTGTT; AAC occurs once in the text CCAACCC, at 2; on rc(Q) it starts at 0, so the forward start is 9 - (0 + 3) = 6
        using EsaSuffixTree tree = WideRun.Memory("CCAACCC");
        ProductMatch reverse = tree.FindMaximalUniqueMatchesToList("AACAACGTT".AsSpan(), 3, StrandMode.Both, StrandAlphabet.Dna).Single(m => m.Strand == Strand.Reverse);
        Assert.That((reverse.TextStart, reverse.QueryStart, reverse.Length, reverse.ForwardQueryStart), Is.EqualTo((2L, 0L, 3, 6L)));
    }

    [Test]
    public void Convention13_TheMumUniquenessOnTheReverseStrand_IsThatOfTheReverseComplementOfTheQuery()
    {
        using EsaSuffixTree tree = WideRun.Memory("CCAACCC");
        IReadOnlyList<ProductMatch> mum = tree.FindMaximalUniqueMatchesToList("AACAACGTT".AsSpan(), 3, StrandMode.Both, StrandAlphabet.Dna);
        Assert.That(mum.Where(m => m.Strand == Strand.Forward).Select(m => (m.TextStart, m.QueryStart, m.Length)), Is.EqualTo(new[] { (1L, 2L, 4) }));
        Assert.That(tree.FindMaximalUniqueMatchesToList("AACAACGTT".AsSpan(), 3, StrandMode.Both, StrandAlphabet.Dna, MumUniqueness.Reference).Count(m => m.Strand == Strand.Forward), Is.GreaterThan(0));
    }

    [Test]
    public void Convention14_ThePalindromicQuery_IsMatchedOnBothStrands()
    {
        using EsaSuffixTree tree = WideRun.Memory("TTGAATTCTT");
        IReadOnlyList<ProductMatch> both = tree.FindMaximalExactMatchesToList("GAATTC".AsSpan(), 6, StrandMode.Both, StrandAlphabet.Dna);
        Assert.That(both.Select(m => (m.Strand, m.TextStart, m.Length)), Is.EqualTo(new[] { (Strand.Forward, 2L, 6), (Strand.Reverse, 2L, 6) }));
    }

    [Test]
    public void Convention15_TheSuffixArrayOrder_IsTheSameSetAsTheTextPositionOrder_AndTheSortedBufferKeepsTheOrderOfTheIntCode()
    {
        using EsaSuffixTree tree = WideRun.Memory(string.Concat(Enumerable.Repeat("ACGTT", 40)));
        const string query = "TTACGTTACG";
        List<WideMatch> ordered = WideRun.Mem(tree, query, 4, WideVariant.Public);
        List<WideMatch> unordered = WideRun.Mem(tree, query, 4, WideVariant.Public, MatchOrder.SuffixArray);
        Assert.That(ordered, Is.EqualTo(WideRun.IntMem(tree, query, 4)));
        Assert.That(unordered.OrderBy(m => m.PositionInQuery).ThenBy(m => m.PositionInText), Is.EqualTo(ordered));
        Assert.That(unordered.Select(m => m.PositionInQuery), Is.Ordered, "the starts are in order in either order");
    }

    [Test]
    public void Convention16_ALongestCommonSubstringWithNoCommonLetter_IsEmpty()
    {
        using EsaSuffixTree tree = WideRun.Memory("AAAA");
        Assert.That(WideMatching.LongestCommonSubstring(tree, "CCCC"), Is.Empty);
        Assert.That(WideMatching.LongestCommonSubstringInfo(tree, "CCCC"), Is.EqualTo((string.Empty, -1L, -1L)));
        Assert.That(WideMatching.FindAllDistinctLongestCommonSubstrings(tree, "CCCC"), Is.Empty);
        (string s, IReadOnlyList<long> a, IReadOnlyList<long> b) = WideMatching.FindAllLongestCommonSubstrings(tree, "CCCC");
        Assert.That((s, a.Count, b.Count), Is.EqualTo((string.Empty, 0, 0)));
    }

    [Test]
    public void Convention17_TheLongestCommonSubstrings_WorkedExample()
    {
        // text ABXAB and query XABAB: the longest common substrings are XAB (text 2, query 0) and ... ABXAB vs XABAB: AB (len 2) twice in each, XAB len 3 once
        using EsaSuffixTree tree = WideRun.Memory("ABXAB");
        Assert.That(WideMatching.LongestCommonSubstringInfo(tree, "XABAB"), Is.EqualTo(("XAB", 2L, 0L)));
        (string s, IReadOnlyList<long> inText, IReadOnlyList<long> inOther) = WideMatching.FindAllLongestCommonSubstrings(tree, "XABAB");
        Assert.That((s, inText.ToArray(), inOther.ToArray()), Is.EqualTo(("XAB", new[] { 2L }, new[] { 0L })));
    }

    [Test]
    public void Convention18_AnAnchorCanOverlapTheNext_AsTheIntCodeDocuments()
    {
        // the example of the int code's remarks: text aba, query ababa, minimum 3 gives (0, 0, 3) and (0, 2, 3)
        using EsaSuffixTree tree = WideRun.Memory("aba");
        Assert.That(WideRun.Anchors(tree, "ababa", 3, WideVariant.Public), Is.EqualTo(new[] { new WideMatch(0, 0, 3), new WideMatch(0, 2, 3) }));
    }

    [Test]
    public void Convention19_AMumWorkedExample_BothAndReference()
    {
        // text TTACGTT, query ACGACGT: ACGT occurs once in each; ACG occurs twice in the query
        using EsaSuffixTree tree = WideRun.Memory("TTACGTT");
        Assert.That(WideRun.Mum(tree, "ACGACGT", 3, MumUniqueness.Both, WideVariant.Public), Is.EqualTo(new[] { new WideMatch(2, 3, 4) }));
        Assert.That(WideRun.Mum(tree, "ACGACGT", 3, MumUniqueness.Reference, WideVariant.Public), Is.EqualTo(WideRun.IntMum(tree, "ACGACGT", 3, MumUniqueness.Reference)));
    }

    [Test]
    public void Convention20_TheQueryMayBeALongSpan_AndTheStreamTakesEmptyChunks()
    {
        string q = string.Concat(Enumerable.Repeat("ACGTTGCA", 5000));
        using EsaSuffixTree tree = WideRun.Memory(string.Concat(Enumerable.Repeat("ACGTTGCA", 100)));
        List<WideMatch> one = WideRun.Mem(tree, q, 8, WideVariant.Public);
        Assert.That(one, Is.Not.Empty);
        Assert.That(WideRun.Diff(one, WideRun.Stream(tree, MatchKind.MaximalExact, q, 8, 4093)), Is.Null);
    }
}
