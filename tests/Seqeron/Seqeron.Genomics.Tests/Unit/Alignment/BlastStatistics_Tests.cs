using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (R1-WP12, A11-3a): Karlin-Altschul bit score / E-value of blastn hits.
/// Expected values: tools/review/oracles/B10/blastn_evalue_oracle.py --table (port of NCBI blast_stat.c
/// BLAST_ComputeLengthAdjustment, verified against NCBI BLAST+ 2.12 blastn on 10 random subjects).
/// </summary>
[TestFixture]
public class BlastStatistics_Tests
{
    private static readonly BlastStatistics.Parameters P = BlastStatistics.GetBlastnGappedParameters(SequenceAligner.BlastDna);

    [Test]
    public void BlastDna_Parameters_AreNcbiTableRow_2_3_5_2()
    {
        // blast_stat.c blastn_values_2_3: { 5, 2, 0.625, 0.41, 0.78, 0.8, -2, 99 }
        Assert.Multiple(() =>
        {
            Assert.That((P.Lambda, P.K, P.H, P.Alpha, P.Beta), Is.EqualTo((0.625, 0.41, 0.78, 0.8, -2.0)));
            Assert.That(P.RoundDown, Is.True);
        });
    }

    [TestCase(1000, 5_000_000, 3, 100.0, 25, 1.4366363252266888e-18, 91.45474424071686)]
    [TestCase(300, 1_000_000, 1, 60.0, 21, 5.920193044471963e-09, 55.387368218492774)]
    [TestCase(500, 10_000_000, 20, 120.0, 25, 5.2163846508470754e-24, 109.4884322518289)]
    [TestCase(100, 100_000, 2, 40.0, 17, 4.724460434366192e-05, 37.35368020738073)]
    public void EValueAndBitScore_MatchOracle(long m, long n, long count, double score, int ell, double e, double bits)
    {
        Assert.Multiple(() =>
        {
            Assert.That(BlastStatistics.ComputeLengthAdjustment(P, m, n, count), Is.EqualTo(ell));
            Assert.That(BlastStatistics.EValue(score, P, m, n, count), Is.EqualTo(e).Within(e * 1e-12));
            Assert.That(BlastStatistics.BitScore(score, P), Is.EqualTo(bits).Within(1e-10));
        });
    }

    [Test]
    public void EValue_OddRawScore_UsesNextLowerEvenScore_AsBlastn()
    {
        // BLAST+ 2.12: raw score 25 is reported with the E-value of 24 (3.1), the bit score of 25 (23.8).
        Assert.Multiple(() =>
        {
            Assert.That(BlastStatistics.EValue(25, P, 400, 65000, 2), Is.EqualTo(BlastStatistics.EValue(24, P, 400, 65000, 2)));
            Assert.That(BlastStatistics.BitScore(25, P), Is.GreaterThan(BlastStatistics.BitScore(24, P)));
        });
    }

    [Test]
    public void UnsupportedScoring_Throws()
    {
        Assert.Throws<ArgumentException>(() => BlastStatistics.GetBlastnGappedParameters(new ScoringMatrix(2, -3, -7, -2)));
        Assert.Throws<ArgumentNullException>(() => BlastStatistics.GetBlastnGappedParameters(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => BlastStatistics.EValue(10, P, 0, 100, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => BlastStatistics.EValue(10, P, 10, 0, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => BlastStatistics.EValue(10, P, 10, 100, 0));
    }
}
