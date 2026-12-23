// Review 2026-09, batch B20, audit R1-WP2 (PARSE-FASTQ-001, QUALITY-STATS-001, PARSE-FASTA-001, PARSE-GENBANK-001).
// Oracles: cutadapt 5.2 (BackAdapter.match_to), dnaio 1.2.5 (paired readers, is_mate), FLASH 1.2.11 (combine_reads.c),
// Biopython 1.89 (location.extract).

using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

[TestFixture]
public class SequenceHandling_ReferenceParity_Tests
{
    private const string Illumina = "AGATCGGAAGAGC";

    private static FastqRecord Rec(string sequence, string id = "r")
        => new(id, "", sequence, new string('I', sequence.Length), Enumerable.Repeat(40, sequence.Length).ToArray());

    #region TrimAdapter = cutadapt 5.2 -a

    [TestCase(Illumina, "ACGTACGTACGTAGATCGGTAGAGCAC", 0.1, 5, true, "ACGTACGTACGT", TestName = "one mismatch")]
    [TestCase(Illumina, "ACGTACGTACGTAGATCGGTAGAGCAC", 0.0, 5, true, "ACGTACGTACGTAGATCGGTAGAGCAC", TestName = "-e 0 rejects it")]
    [TestCase(Illumina, "ACGTACGTACGTAGATCGAAGAGCAC", 0.1, 5, true, "ACGTACGTACGT", TestName = "deletion")]
    [TestCase(Illumina, "ACGTACGTACGTAGATCGAAGAGCAC", 0.1, 5, false, "ACGTACGTACGTAGATCGAAGAGCAC", TestName = "--no-indels rejects deletion")]
    [TestCase(Illumina, "ACGTACGTACGTAGATCTGGAAGAGCAC", 0.1, 5, true, "ACGTACGTACGT", TestName = "insertion")]
    [TestCase(Illumina, "ACGTACGTACGTagatcgg", 0.1, 5, true, "ACGTACGTACGT", TestName = "lower-case partial")]
    [TestCase(Illumina, "ACGTACGTACGTAGATNGGAAGAGC", 0.1, 5, true, "ACGTACGTACGT", TestName = "read N is a mismatch")]
    [TestCase("AGATNGGAAGAGC", "ACGTACGTACGTAGATCGGAAGAGCTT", 0.0, 5, true, "ACGTACGTACGT", TestName = "adapter N wildcard")]
    [TestCase("AGATNGGAAGAGC", "ACGTACGTACGTAGATAGGTAGAGCTT", 0.1, 5, true, "ACGTACGTACGT", TestName = "N wildcard plus mismatch")]
    [TestCase("AGRTCG", "TTTTTTAGATCG", 0.0, 5, true, "TTTTTT", TestName = "adapter IUPAC R")]
    [TestCase("AC", "ACGT", 0.1, 5, true, "", TestName = "adapter shorter than -O, at position 0")]
    [TestCase("AC", "GGGGAC", 0.1, 5, true, "GGGG", TestName = "adapter shorter than -O, at the end")]
    [TestCase("GAT", "CCCCGA", 0.1, 5, true, "CCCCGA", TestName = "short adapter must still be complete")]
    [TestCase(Illumina, "ACGTACGTACGTAGATCGGTTGAGCAC", 2.0, 5, true, "ACGTACGTACGT", TestName = "-e 2 errors")]
    [TestCase(Illumina, "ACGTACGTACGTAGATCGGTTGAGCAC", 0.1, 5, true, "ACGTACGTACGTAGATCGGTTGAGCAC", TestName = "two errors exceed 0.1")]
    [TestCase("A", "T", 1.0, 5, true, "T", TestName = "empty k-mer of cutadapt prefilter (1)")]
    [TestCase("AC", "GTN", 2.0, 8, true, "GTN", TestName = "empty k-mer of cutadapt prefilter (2)")]
    public void TrimAdapter_MatchesCutadapt(string adapter, string read, double errorRate, int minOverlap, bool indels, string expected)
    {
        var trimmed = FastqParser.TrimAdapter(Rec(read), adapter, minOverlap, errorRate, indels);

        Assert.That(trimmed.Sequence, Is.EqualTo(expected));
        Assert.That(trimmed.QualityString, Has.Length.EqualTo(expected.Length));
        Assert.That(trimmed.QualityScores, Has.Count.EqualTo(expected.Length));
    }

    [Test]
    public void TrimAdapter_DefaultErrorRateIsCutadaptsPointOne()
        => Assert.That(FastqParser.TrimAdapter(Rec("ACGTACGTACGTAGATCGGTAGAGCAC"), Illumina).Sequence, Is.EqualTo("ACGTACGTACGT"));

    [Test]
    public void TrimAdapter_InvalidArguments_Throw()
    {
        var rec = Rec("ACGT");
        Assert.Throws<ArgumentOutOfRangeException>(() => FastqParser.TrimAdapter(rec, "ACGT", 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => FastqParser.TrimAdapter(rec, "ACGT", 5, -0.1));
        Assert.Throws<ArgumentOutOfRangeException>(() => FastqParser.TrimAdapter(rec, "ACGT", 5, double.NaN));
        Assert.Throws<ArgumentException>(() => FastqParser.TrimAdapter(rec, "ACJT"));
        Assert.Throws<ArgumentException>(() => FastqParser.TrimAdapter(rec, "NNNN"));
        Assert.Throws<ArgumentException>(() => FastqParser.TrimAdapter(rec, "ACGTX"));
    }

    #endregion

    #region Paired reads = dnaio

    [Test]
    public void InterleavePairedReads_MoreReadsInFile2_Throws()
    {
        var ex = Assert.Throws<FormatException>(() =>
            FastqParser.InterleavePairedReads(new[] { Rec("A") }, new[] { Rec("C"), Rec("G") }).ToList());
        Assert.That(ex!.Message, Does.Contain("more reads in file 2 than in file 1"));
    }

    [Test]
    public void SplitInterleavedReads_OddCount_Throws()
    {
        var ex = Assert.Throws<FormatException>(() =>
            FastqParser.SplitInterleavedReads(new[] { Rec("A", "a/1"), Rec("C", "a/2"), Rec("G", "b/1") }));
        Assert.That(ex!.Message, Does.Contain("'b/1' has no partner"));
    }

    // dnaio 1.2.5 SequenceRecord.is_mate.
    [TestCase("a/1", "a/2", true)]
    [TestCase("a", "a", true)]
    [TestCase("a3", "a1", true)]
    [TestCase("r1a", "r2a", false)]
    [TestCase("a", "a1", false)]
    [TestCase("a/1", "b/2", false)]
    public void CheckNames_FollowsDnaioIsMate(string first, string second, bool mates)
    {
        var r1 = new[] { Rec("A", first) };
        var r2 = new[] { Rec("C", second) };
        TestDelegate interleave = () => FastqParser.InterleavePairedReads(r1, r2, checkNames: true).ToList();
        TestDelegate split = () => FastqParser.SplitInterleavedReads(new[] { r1[0], r2[0] }, checkNames: true);

        if (mates)
        {
            Assert.DoesNotThrow(interleave);
            Assert.DoesNotThrow(split);
        }
        else
        {
            Assert.Throws<FormatException>(interleave);
            Assert.Throws<FormatException>(split);
        }

        Assert.DoesNotThrow(() => FastqParser.InterleavePairedReads(r1, r2).ToList(), "names are not checked by default");
    }

    #endregion

    #region Consensus quality = FLASH

    [Test]
    public void CombineOverlap_MatchesFlash()
    {
        // FLASH 1.2.11 output for this pair (read 2 given here already reverse-complemented): agreeing columns keep the higher
        // quality, disagreeing ones take the better base with max(2, |q1 - q2|), a tie takes read 2 unless it is N.
        var (sequence, quality) = QualityScoreAnalyzer.CombineOverlap(
            "ACGTACGTACGGTTAACCGGATCAGTACGATGCAT", "IIIIIIIIIIIIIIIIIIIIIIIII55III#5III",
            "ACGAACGTGCGGCTAACCGGATCAGGACGATNNTT", "III5IIIIIIII#IIIIIIIIIIIIIIIIII#I$I");

        Assert.That(sequence, Is.EqualTo("ACGTACGTGCGGTTAACCGGATCAGGACGATGCAT"));
        Assert.That(quality, Is.EqualTo("III5IIII#IIIGIIIIIIIIIIII5IIIII3#FI"));
    }

    [Test]
    public void CombineOverlap_UnequalLengths_Throws()
        => Assert.Throws<ArgumentException>(() => QualityScoreAnalyzer.CombineOverlap("AC", "II", "A", "I"));

    [Test]
    public void CalculateConsensusQuality_IsFlashRuleForAgreeingColumns()
    {
        var expected = QualityScoreAnalyzer.CombineOverlap("ACGT", "I5#I", "ACGT", "5I5#").Quality;
        Assert.That(QualityScoreAnalyzer.CalculateConsensusQuality(new[] { "I5#I", "5I5#" }), Is.EqualTo(expected));
    }

    #endregion

    #region Soft-masked complement extraction = Biopython location.extract

    [TestCase("complement(3..12)", "acgtNNacGG")]
    [TestCase("join(1..6,complement(11..18))", "aaCCgtACgtRYac")]
    [TestCase("complement(join(1..4,9..14))", "RYacgtGGtt")]
    [TestCase("join(complement(21..26),1..4)", "acgtACaaCC")]
    public void ResolveLocationSequence_KeepsSoftMasking(string location, string expected)
        => Assert.That(FeatureLocationHelper.ResolveLocationSequence(location, "aaCCgtNNacgtRYacGTACGTacgt", null),
            Is.EqualTo(expected));

    #endregion

    #region FASTA alphabets

    [TestCase("ſ", SequenceAlphabet.IupacNucleotide)] // U+017F upper-cases to 'S' under invariant rules
    [TestCase("ſ", SequenceAlphabet.Protein)]
    [TestCase("ı", SequenceAlphabet.Protein)]         // U+0131 -> 'I'
    public void AlphabetParse_NonAsciiLetter_IsRejected(string letter, SequenceAlphabet alphabet)
    {
        var ex = Assert.Throws<ArgumentException>(() => FastaParser.Parse($">x\nAC{letter}G\n", alphabet).ToList());
        Assert.That(ex!.Message, Does.Contain($"'{letter}' at position 2"));
    }

    [TestCase("acgturyswkmbdhvn-", SequenceAlphabet.IupacNucleotide)]
    [TestCase("acgu", SequenceAlphabet.Rna)]
    [TestCase("acdefghiklmnpqrstvwybzjxuo*", SequenceAlphabet.Protein)]
    [TestCase("acgt", SequenceAlphabet.StrictDna)]
    public void AlphabetParse_AcceptsItsCodeSet(string sequence, SequenceAlphabet alphabet)
        => Assert.That(FastaParser.Parse($">x\n{sequence}\n", alphabet).Single().Sequence,
            Is.EqualTo(sequence.ToUpperInvariant()));

    #endregion
}
