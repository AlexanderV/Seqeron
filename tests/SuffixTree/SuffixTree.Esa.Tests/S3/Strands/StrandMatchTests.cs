using ProductMatch = SuffixTree.Esa.StrandMatch;

namespace SuffixTree.Esa.Tests.S3.Strands;

/// <summary>
/// S3.2, G1: the matches of a query on the strands (<see cref="StrandSearch.FindMaximalExactMatches"/> and <see cref="StrandSearch.FindMaximalUniqueMatches"/>: MEM, MUM <c>Both</c> and <c>Reference</c>, on
/// <c>Forward</c>, <c>Reverse</c> and <c>Both</c>) against the S3.1 oracle on the generated cases, in memory and over an opened container; the uniqueness of a MUM in the query on the reverse strand; the refusal of a
/// query letter without a complement before any matching; the forward strand needs no complement.
/// </summary>
[TestFixture]
public class StrandMatchTests
{
    [TestCase(false)]
    [TestCase(true)]
    public void Matches_EqualOracle_OnStrandCases_DnaAndRna(bool rna)
    {
        (Tally memory, Tally container) = StrandCountTests.RunCases(rna, S3Seeds.Default, S3Cases.DefaultCases, StrandSupport.ContainerStride, "default", "matches", StrandSupport.CheckMatches);
        Assert.That(memory.Differences + container.Differences, Is.Zero, memory.First ?? container.First);
        Assert.That(memory.Cases, Is.GreaterThanOrEqualTo(9L * S3Cases.DefaultCases));
        Assert.That(container.Cases, Is.GreaterThan(0), "a subset of the cases also runs over an opened container");
    }

    [Test]
    public void TheMumUniquenessOnTheReverseStrand_IsThatOfTheReverseComplementOfTheQuery()
    {
        // Q = AACAACGTT: AAC occurs twice in Q and once in rc(Q) = AACGTTGTT; the text holds AAC once
        const string text = "CCAACCC", query = "AACAACGTT";
        using EsaSuffixTree tree = StrandSupport.Memory(text);
        IReadOnlyList<ProductMatch> mum = tree.FindMaximalUniqueMatches(query, 3, StrandMode.Both, StrandAlphabet.Dna);
        ProductMatch reverse = mum.Single(m => m.Strand == Strand.Reverse);
        Assert.That((reverse.TextStart, reverse.QueryStart, reverse.Length, reverse.ForwardQueryStart), Is.EqualTo((2L, 0L, 3, 6L)));
        Assert.That(mum.Where(m => m.Strand == Strand.Forward).Select(m => (m.TextStart, m.QueryStart, m.Length)), Is.EqualTo(new[] { (1L, 2L, 4) }),
            "on the forward strand AAC occurs twice in the query, so only CAAC is unique");
        Assert.That(tree.FindMaximalUniqueMatches(query, 3, StrandMode.Forward, StrandAlphabet.Dna), Has.Count.EqualTo(1));
        Assert.That(tree.FindMaximalUniqueMatches(query, 3, StrandMode.Reverse, StrandAlphabet.Dna, MumUniqueness.Reference).Count, Is.EqualTo(1));
        Assert.That(tree.FindMaximalUniqueMatches(query, 3, StrandMode.Both, StrandAlphabet.Dna, MumUniqueness.Reference).Count(m => m.Strand == Strand.Forward), Is.GreaterThan(0),
            "the reference-only uniqueness keeps the forward matches that occur twice in the query");
        IReadOnlyList<S3.StrandMatch> oracle = StrandsByDefinition.Mums(text, query, 3, MumUniqueness.Both, OracleStrandMode.Both, OracleAlphabet.Dna);
        Assert.That(oracle, Has.Count.EqualTo(mum.Count));
    }

    [Test]
    public void AQueryLetterWithoutAComplement_IsRefusedByName_BeforeAnyMatching_AndTheForwardStrandNeedsNone()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("ACGTXACGT");
        Assert.That(tree.FindMaximalExactMatches("ACGTX", 3, StrandMode.Forward, StrandAlphabet.Dna), Is.Not.Empty);
        foreach (StrandMode mode in new[] { StrandMode.Reverse, StrandMode.Both })
        {
            var ex = Assert.Throws<ArgumentException>(() => tree.FindMaximalExactMatches("ACGTX", 3, mode, StrandAlphabet.Dna));
            Assert.That(ex!.Message, Does.Contain("'X'").And.Contain("U+0058").And.Contain("index 4"));
            Assert.Throws<ArgumentException>(() => tree.FindMaximalUniqueMatches("aCGT", 2, mode, StrandAlphabet.Dna));
        }

        Assert.Throws<ArgumentNullException>(() => tree.FindMaximalExactMatches(null!, 3, StrandMode.Both, StrandAlphabet.Dna));
        Assert.Throws<ArgumentNullException>(() => StrandSearch.FindMaximalExactMatches(null!, "ACG", 3, StrandMode.Both, StrandAlphabet.Dna));
        Assert.Throws<ArgumentNullException>(() => StrandSearch.FindMaximalUniqueMatches(null!, "ACG", 3, StrandMode.Both, StrandAlphabet.Dna));
        Assert.Throws<ArgumentOutOfRangeException>(() => tree.FindMaximalUniqueMatches("ACG", 3, (StrandMode)9, StrandAlphabet.Dna));
        Assert.Throws<ArgumentNullException>(() => tree.FindMaximalExactMatches("ACG", 3, StrandMode.Both, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => tree.FindMaximalExactMatches("ACG", 3, (StrandMode)9, StrandAlphabet.Dna));
    }

    [Test]
    public void TheMatchesEdgeCases_EmptyQuery_QueryLongerThanTheText_NoMatch()
    {
        using EsaSuffixTree tree = StrandSupport.Memory("ACGT");
        foreach (StrandMode mode in Enum.GetValues<StrandMode>())
        {
            Assert.That(tree.FindMaximalExactMatches(string.Empty, 1, mode, StrandAlphabet.Dna), Is.Empty, "the empty query");
            Assert.That(tree.FindMaximalExactMatches("TTTTTTTTTTTTTTTT", 2, mode, StrandAlphabet.Dna), Is.Empty, "a query longer than the text that matches nowhere");
        }

        IReadOnlyList<ProductMatch> longer = tree.FindMaximalExactMatches("ACGTACGTACGT", 4, StrandMode.Both, StrandAlphabet.Dna);
        Assert.That(longer.Where(m => m.Strand == Strand.Forward).Select(m => (m.TextStart, m.QueryStart, m.Length)), Is.EqualTo(new[] { (0L, 0L, 4), (0L, 4L, 4), (0L, 8L, 4) }));
        Assert.That(longer.Count(m => m.Strand == Strand.Reverse), Is.EqualTo(3), "ACGT is its own reverse complement");
    }

    [Test]
    public void TheTreeOverAContainer_GivesTheSameMatchesAsTheTreeInMemory()
    {
        var tally = new Tally();
        foreach (StrandCase c in StrandSupport.Cases(false, S3Seeds.Default, 600))
        {
            if (StrandSupport.FirstRefused(c.Alphabet, c.Query) >= 0) continue;
            using EsaSuffixTree memory = StrandSupport.Memory(c.Text);
            using EsaSuffixTree? file = StrandSupport.Container(c.Text);
            if (file is null) continue;
            tally.Count(1, 1, 1);
            StrandAlphabet alphabet = StrandAlphabet.Dna;
            if (!memory.FindMaximalExactMatches(c.Query, c.MinLength, StrandMode.Both, alphabet).SequenceEqual(file.FindMaximalExactMatches(c.Query, c.MinLength, StrandMode.Both, alphabet))) tally.Differ($"{c}: MEM");
            if (!memory.FindMaximalUniqueMatches(c.Query, c.MinLength, StrandMode.Both, alphabet).SequenceEqual(file.FindMaximalUniqueMatches(c.Query, c.MinLength, StrandMode.Both, alphabet))) tally.Differ($"{c}: MUM");
        }

        StrandSupport.Report("matches-container-vs-memory", "default", "Dna", "memory+container", tally);
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThan(300));
    }
}
