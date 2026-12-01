using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Tree;

/// <summary>
/// Hypothesis H-OCC (ADR-001 section 4) on the real engine: the edge of every internal node records the leftmost occurrence of its string,
/// <c>min SA[lb..rb]</c>. <see cref="LeftmostOccurrence"/> computes it for all internal intervals in one bottom-up scan; this fixture checks it against
/// the definition (the minimum over the suffix-array range). That the Ukkonen and v6 trees agree with the rule is checked by the Traverse streams in
/// <see cref="EsaTraverseTests"/>.
/// </summary>
[TestFixture]
public class LeftmostOccurrenceTests
{
    private static void AssertMatchesDefinition(string text, string context)
    {
        EsaIndex index = EsaIndex.Build(text);
        int[] occ = LeftmostOccurrence.Compute(index.SuffixArray, index.Lcp);
        foreach (BruteInterval x in BruteLcpTree.Intervals(index.Lcp.ToArray()))
        {
            int expected = int.MaxValue;
            for (int r = x.Lb; r <= x.Rb; r++) expected = Math.Min(expected, index.SuffixArray[r]);
            Assert.That(occ[x.LIndices[0]], Is.EqualTo(expected), $"{context} interval [{x.Lb}..{x.Rb}]");
        }
    }

    [Test]
    public void Banana_EveryInternalNode()
    {
        AssertMatchesDefinition("banana", "banana");
        AssertMatchesDefinition("mississippi", "mississippi");
        AssertMatchesDefinition("abracadabra", "abracadabra");
    }

    [Test]
    public void AllSmallStrings()
    {
        foreach (var (sigma, maxLen) in new[] { (2, 10), (3, 6), (4, 5) })
            foreach (string s in ExhaustiveStrings.All(sigma, maxLen).Where(s => s.Length > 0))
                AssertMatchesDefinition(s, $"'{s}'");
    }

    [Test]
    public void AdversarialAndRandomTexts()
    {
        var rng = new SplitMix64(0x1B05);
        for (int i = 0; i < 30; i++)
        {
            int n = 1 + rng.NextInt(300);
            ulong seed = rng.Next();
            foreach (var (name, text) in StringFamilies.Adversarial(n, seed).Where((_, k) => (k + i) % 3 == 0))
                AssertMatchesDefinition(text, $"{name} n {n}");
        }
    }

    [Test]
    public void EmptyText_HasNoInternalNode()
    {
        EsaIndex index = EsaIndex.Build("");
        Assert.That(LeftmostOccurrence.Compute(index.SuffixArray, index.Lcp), Has.Length.EqualTo(1));
    }

    /// <summary>
    /// S2.6, first commit (a gap that the orchestrator's mutant o36_07 of the second pass of S2.5 found): a suffix array entry of exactly <c>n + 1</c> (the first value outside <c>0..n</c>) while every other entry is valid. The guard
    /// of <see cref="LeftmostOccurrence.Compute(SaView, CompactLcp)"/> is <c>(ulong)leaf &gt; (ulong)n</c>; the boundary mutant <c>(ulong)leaf &gt; (ulong)n + 1</c> accepted it, and no test put one entry at exactly that value
    /// (the other tests use 100, <c>int.MaxValue</c>, -1 and the repeated entries that other checks would also refuse). The entry is never the minimum of an interval of two leaves or more, so the scan itself cannot notice it: the guard is the
    /// only refusal, at every rank and for texts of every shape.
    /// </summary>
    [TestCase("abracadabra")]
    [TestCase("aaaaaaaaaaaa")]
    [TestCase("mississippi")]
    [TestCase("abababababab")]
    [TestCase("a")]
    [TestCase("ab")]
    public void AnEntryOfExactlyNPlusOne_AtAnyRank_IsInvalidData_WhileTheNeighbourEntriesAreValid(string text)
    {
        EsaIndex index = EsaIndex.Build(text);
        int n = text.Length;
        for (int rank = 0; rank <= n; rank++)
        {
            int[] sa = (int[])index.SuffixArray.Clone();
            sa[rank] = n + 1;
            Assert.That(() => LeftmostOccurrence.Compute(sa, index.Lcp), Throws.TypeOf<InvalidDataException>().With.Message.Contain("suffix array"), $"{text}: rank {rank} holds {n + 1}");
        }
        // the clean array is accepted: the guard is a boundary, not a refusal of every array
        Assert.That(LeftmostOccurrence.Compute(index.SuffixArray, index.Lcp), Has.Length.EqualTo(n + 1));
    }

    /// <summary>The value n itself is a position of the text (the empty suffix at rank 0): the clean array has it, and the guard must accept it at every width of the call.</summary>
    [Test]
    public void TheEntryN_OfTheEmptySuffix_IsAccepted_AndAnyLargerOneIsNot()
    {
        EsaIndex index = EsaIndex.Build("banana");
        Assert.That(index.SuffixArray[0], Is.EqualTo(6));
        Assert.That(() => LeftmostOccurrence.Compute(index.SuffixArray, index.Lcp), Throws.Nothing);
        foreach (int bad in new[] { 7, 8, 100, int.MaxValue })
        {
            int[] sa = (int[])index.SuffixArray.Clone();
            sa[3] = bad;
            Assert.That(() => LeftmostOccurrence.Compute(sa, index.Lcp), Throws.TypeOf<InvalidDataException>(), $"entry {bad}");
        }
    }
}
