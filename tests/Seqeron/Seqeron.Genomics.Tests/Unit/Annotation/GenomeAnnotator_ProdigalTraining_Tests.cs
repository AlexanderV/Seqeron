using Seqeron.Genomics.Annotation;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// Prodigal's training truncation (<c>read_seq_training</c>, <c>MAX_SEQ</c> 32,000,000; B17 WP27). The expected lengths are the
/// "bp seq created" numbers of <c>prodigal</c> 2.6.3 on FASTA files with these record lengths and line widths
/// (tools/review/oracles/B17/prodigal_truncation_oracle.py).
/// </summary>
[TestFixture]
public class GenomeAnnotator_ProdigalTraining_Tests
{
    private const int OneLine = 1_000_000_000;

    [TestCase(new[] { 32_474_354 }, OneLine, 31_996_800)]                 // one line: read in pieces of 9999
    [TestCase(new[] { 32_026_666 }, 70, 31_990_000)]
    [TestCase(new[] { 32_388_459 }, 9999, 31_996_800)]
    [TestCase(new[] { 31_989_971, 410_583, 245_134 }, 25_000, 31_999_994)] // cut inside the second record, closing spacer
    [TestCase(new[] { 31_989_998, 334_974, 417_319 }, 60, 31_990_022)]     // stop on the second header: two spacers
    [TestCase(new[] { 31_989_994, 74_559, 22_333 }, 60, 31_990_018)]
    [TestCase(new[] { 25_966_225, 2_948_097 }, 70, 28_914_346)]            // below the limit: every record and spacer
    public void TrainingInput_LongerThan32Mb_IsCutAsByProdigal(int[] lengths, int lineWidth, int expected)
    {
        var records = lengths.Select(n => new string('A', n)).ToList();

        var (sequence, _) = ProdigalEngine.TrainingInput(records, lineWidth);

        Assert.That(sequence.Length, Is.EqualTo(expected));
    }

    [Test]
    public void TrainRbsModel_LineWidthBelowOne_Throws()
        => Assert.Throws<ArgumentOutOfRangeException>(() => GenomeAnnotator.TrainRbsModel([new string('A', 30_000)], true, true, 11, 0));
}
