using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// <see cref="BlastNucleotideSearch"/>: every expected value is the output of BLAST+ 2.12.0
/// <c>blastn -dust no -subject</c> (default megablast task, word 28) for the same sequences
/// (oracle tools/review/oracles/B17/blastn_oracle.py).
/// </summary>
[TestFixture]
[Category("Alignment")]
public class BlastNucleotideSearch_Tests
{
    private const string Gene =
        "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTCAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCACGTCAATACGGTTCAATGCC";
    private const string Other =
        "CTACTGCATGCTCTTGTGGTTCATCTGCATGGAGAGGGTGGGCATGGGTGGGGGTGCTGGCCCGTGATCTGGACCTCCCA";
    private const string TwoMismatches =
        "TCCACAGCTCATTGTACCGAGTGTAGAGAGGGATCACAGTCTACACTGCTCACTCCAACCACGGCCCCTGAGTCCGAGGAGAGGGTGCTTCAGAGTATGTCTACCACTGGGTAGGATACGGCGGAGGGCACGTCAATACGGTTCAATGCCGGGCTTGTCCTTCCAGATAG";
    private const string ReverseWithDeletion =
        "CGTTTCTGTTTCGGTGGCATTGAACCGTATTGACGTGCCCTCCGCCGTATCCTACCCAGTGGTATACATACTCTGAAGCACCTCCTCGGACTCAGGGGCCGGGGTTGGAGTGAGCAGTGTAGACTGTGATCCGTAGGTGCTAATCGACTATGCTACT";
    private const string LongInsertion =
        "GCGGTTAACGGGGATGGCAAGGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTGTACATTTTTTCGTAGATGTGCCTTGCTAACGAAAGTATTAAACACGTCCCTCACAATAGAATCATAGTTGGACGCGCGACGGCCGTTCCAGAAAATCTTTGAATACTCAATCCTGCGGGTTCGGTGACCTAAAACCCATTGATTGTGTTACCCAGTTCGAGCGCATAGGGAATTCAGGTCCACACATGGCTGGATCCCCATGATATTCAAGAACTATACATTAAGTTGAACCTCCAGAACACATGTTTCAGTCACGTAGTGCCATCATCGATCACGGAATGTAGCATCAATGATCGAGCCAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCACGTCAATACGGTTCAATGCCCGTGGAAAAAACGTGACTCG";
    private const string Ambiguous =
        "CGGACCAGCCGGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGNGTCCGAGGAGAGGGTGCTTCAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCACGTCAATACGGTTCAATGCCTTTAGGTCTT";

    private static IReadOnlyList<BlastNucleotideSearch.Hit> Search(
        string query, string[] subjects, BlastNucleotideSearch.Options? options = null)
        => new BlastNucleotideSearch.Database(subjects).Search(query, options);

    private static void AssertHit(BlastNucleotideSearch.Hit hit, int subject, bool reverse, int score,
        (int Start, int End) query, (int Start, int End) target, int identities, int gaps, int columns,
        double bitScore, double eValue)
    {
        Assert.Multiple(() =>
        {
            Assert.That((hit.SubjectIndex, hit.IsReverseStrand, hit.Score), Is.EqualTo((subject, reverse, score)));
            Assert.That((hit.QueryStart, hit.QueryEnd), Is.EqualTo(query));
            Assert.That((hit.SubjectStart, hit.SubjectEnd), Is.EqualTo(target));
            Assert.That((hit.Identities, hit.Gaps, hit.Columns), Is.EqualTo((identities, gaps, columns)));
            Assert.That(hit.BitScore, Is.EqualTo(bitScore).Within(5e-4));
            Assert.That(hit.EValue, Is.EqualTo(eValue).Within(eValue * 1e-4));
        });
    }

    [Test]
    public void Search_Mismatches_ReportsBlastScoreBitScoreAndEValue()
        => AssertHit(Search(TwoMismatches, [Other, Gene]).Single(), 1, false, 114, (30, 149), (0, 119), 118, 0, 120,
            211.638, 5.72011e-60);

    [Test]
    public void Search_ReverseStrandWithDeletion_ReportsGappedAlignment()
        => AssertHit(Search(ReverseWithDeletion, [Gene]).Single(), 0, true, 109, (15, 131), (0, 119), 117, 3, 120,
            202.405, 1.96063e-57);

    [Test]
    public void Search_LongInsertion_XDropSplitsTheAlignment()
    {
        var hits = Search(LongInsertion, [Gene]);

        Assert.That(hits, Has.Count.EqualTo(2));
        AssertHit(hits[0], 0, false, 60, (20, 79), (0, 59), 60, 0, 60, 111.919, 1.01963e-29);
        AssertHit(hits[1], 0, false, 60, (380, 439), (60, 119), 60, 0, 60, 111.919, 1.01963e-29);
    }

    [Test]
    public void Search_AmbiguousBase_IsNoIdentity()
        => AssertHit(Search(Ambiguous, [Gene]).Single(), 0, false, 118, (10, 129), (0, 119), 119, 0, 120,
            219.025, 1.72469e-62);

    [Test]
    public void Search_EValueAndIdentityCutOffs_FilterHits()
    {
        Assert.That(Search(LongInsertion, [Gene], new BlastNucleotideSearch.Options { MaxEValue = 1e-40 }), Is.Empty);
        Assert.That(Search(TwoMismatches, [Gene], new BlastNucleotideSearch.Options { PercentIdentity = 99 }), Is.Empty);
        Assert.That(Search(TwoMismatches, [Gene], new BlastNucleotideSearch.Options { PercentIdentity = 98 }),
            Has.Count.EqualTo(1));
    }

    [Test]
    public void Search_RepeatedSegment_ReportsEveryHspBlastnReports()
    {
        // blastn: 31 HSPs, query 41-70 against every 30-bp window of the 60-bp subject (E = 3.34521e-14).
        var hits = Search(new string('C', 40) + new string('A', 30), [new string('A', 60)]);

        Assert.That(hits.Select(h => (h.QueryStart, h.SubjectStart, h.Score)),
            Is.EqualTo(Enumerable.Range(0, 31).Select(i => (40, i, 30))));
        Assert.That(hits[0].EValue, Is.EqualTo(3.34521e-14).Within(1e-18));
    }

    [Test]
    public void Search_InvalidArgumentsAndEmptyInput()
    {
        var database = new BlastNucleotideSearch.Database([Gene]);

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => _ = new BlastNucleotideSearch.Database([Gene], 0));
            Assert.Throws<ArgumentNullException>(() => _ = new BlastNucleotideSearch.Database(null!));
            Assert.Throws<ArgumentNullException>(() => database.Search(null!));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => database.Search(Gene, new BlastNucleotideSearch.Options { MaxEValue = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => database.Search(Gene, new BlastNucleotideSearch.Options { PercentIdentity = 101 }));
            Assert.That(database.Search(string.Empty), Is.Empty);
            Assert.That(new BlastNucleotideSearch.Database([]).Search(Gene), Is.Empty);
        });
    }

    // blastn 2.12.0 -dust no. In the small-table mini-extension BLAST+ compares the query packed to 2 bits, where N reads
    // as G: the seed "matches" across the N and is then rejected by the lookup-table verification (s_TypeOfWord).
    [TestCase('N', 0)]
    [TestCase('R', 1)]
    public void Search_AmbiguityBeforeTheOnlyLongRun_SeedsAsBlastPacksIt(char ambiguity, int expectedHits)
    {
        const string subject = "TGCAGAGCCGCCCCGCCTTTGTGATAGCCTAAATGAATCATTTTAAAAGCGAGGCGGATTCACGACG";
        string query = "TGCAGAGCCGCCCC" + ambiguity + "CCTTTGTGATAGCCTAAATGAATCCTTTTATAAGCGAGCCGGGC";

        var hits = new BlastNucleotideSearch.Database([subject], 24).Search(query);

        Assert.That(hits, Has.Count.EqualTo(expectedHits));
    }

    // blastn 2.12.0 -dust no -word_size 11: the ungapped X-drop equals the cut-off score (x_dropoff_init is 0), which
    // decides the gapped start and so the alignment inside this G-rich repeat.
    [Test]
    public void Search_LowComplexityRepeat_MatchesBlastGapPlacement()
    {
        const string query = "GGGGGCGGGGGTTAGGGGGGGCGGCGGTGGGAGGGGACGGGTACTG";
        const string subject = "GGGGGCGGGGGGGTGGGGGGGGGGCGGGGTGGGGGGGGCGGGTCTG";

        var hit = new BlastNucleotideSearch.Database([subject], 11).Search(query).Single();

        Assert.Multiple(() =>
        {
            Assert.That((hit.Score, hit.Identities, hit.Gaps, hit.Columns), Is.EqualTo((19, 40, 6, 49)));
            Assert.That((hit.QueryStart, hit.QueryEnd, hit.SubjectStart, hit.SubjectEnd), Is.EqualTo((0, 45, 0, 45)));
            Assert.That(hit.BitScore, Is.EqualTo(36.2066).Within(1e-3));
        });
    }

    [Test]
    public void Search_ReportsAlignedRowsInQueryOrientation()
    {
        const string subject = "ACGTTGCATGGACCATTTGACAGGCATCAGTTACGGATCCAATG";
        string query = Seqeron.Genomics.Core.DnaSequence.GetReverseComplementString(subject);

        var hit = new BlastNucleotideSearch.Database([subject]).Search(query).Single();

        // BLAST+ writes Hsp_qseq forward and Hsp_hseq reverse-complemented for a minus-strand hit.
        Assert.Multiple(() =>
        {
            Assert.That(hit.IsReverseStrand, Is.True);
            Assert.That(hit.AlignedQuery, Is.EqualTo(query));
            Assert.That(hit.AlignedSubject, Is.EqualTo(query));
        });
    }

    // blastn 2.12.0 -subject: no exact 16-mer exists between these rows. The hit is seeded only because BLAST+ packs each
    // subject ambiguity code as a pseudo-random base (CRandom seeded with the subject length).
    [Test]
    public void Search_AmbiguitiesInTheSubject_SeedOnTheBasesBlastPacksThem()
    {
        const string query = "CGTGCGAACGCAGCGTAAGAGGAGGGCTAGCTGCGTCGAGATCGGGATCTCAAAACCATC";
        const string subject = "CGTGCGAACGCARCGTAAGAGGAGGNCTAGCTGCGTCGNGATCGGGATCTCRAAACCATC";

        var hit = new BlastNucleotideSearch.Database([subject], 16).Search(query).Single();

        Assert.Multiple(() =>
        {
            Assert.That((hit.Score, hit.Identities, hit.Gaps, hit.Columns), Is.EqualTo((52, 56, 0, 60)));
            Assert.That(hit.BitScore, Is.EqualTo(97.1461).Within(1e-3));
        });
    }

    // blastn 2.12.0 counts equal codes as identities: N against N is identical, although it does not score as a match.
    [Test]
    public void Search_SameAmbiguityCodeInBothSequences_CountsAsIdentity()
    {
        const string sequence = "CGTGCGAACGCAGCGTAAGAGGAGGGCTAGNTGCGTCGAGATCGGGATCTCAAAACCATC";

        var hit = new BlastNucleotideSearch.Database([sequence], 16).Search(sequence).Single();

        Assert.That((hit.Score, hit.Identities, hit.Columns), Is.EqualTo((58, 60, 60)));
    }
}
