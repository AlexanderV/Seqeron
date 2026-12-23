namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class ChromosomeAnalyzerTests
{
    // NOTE: Karyotype Analysis Tests moved to ChromosomeAnalyzer_Karyotype_Tests.cs
    // as part of CHROM-KARYO-001 test unit consolidation

    // NOTE: Telomere Analysis Tests moved to ChromosomeAnalyzer_Telomere_Tests.cs
    // as part of CHROM-TELO-001 test unit consolidation

    // NOTE: Centromere Analysis Tests moved to ChromosomeAnalyzer_Centromere_Tests.cs
    // as part of CHROM-CENT-001 test unit consolidation

    // NOTE: Aneuploidy Detection Tests moved to ChromosomeAnalyzer_Aneuploidy_Tests.cs
    // as part of CHROM-ANEU-001 test unit consolidation

    // NOTE: G-band and heterochromatin tests: ChromosomeAnalyzer_GBands_Tests.cs, ChromosomeAnalyzer_Heterochromatin_Tests.cs

    // NOTE: Synteny Analysis Tests moved to ChromosomeAnalyzer_Synteny_Tests.cs
    // as part of CHROM-SYNT-001 test unit consolidation

    #region Utility Method Tests

    [Test]
    public void CalculateArmRatio_Metacentric_ReturnsNearOne()
    {
        double ratio = ChromosomeAnalyzer.CalculateArmRatio(
            centromerePosition: 50000000, chromosomeLength: 100000000);

        Assert.That(ratio, Is.InRange(0.9, 1.1));
    }

    [Test]
    public void CalculateArmRatio_Acrocentric_ReturnsLow()
    {
        double ratio = ChromosomeAnalyzer.CalculateArmRatio(
            centromerePosition: 10000000, chromosomeLength: 100000000);

        Assert.That(ratio, Is.LessThan(0.15));
    }

    [Test]
    public void CalculateArmRatio_CentromereAtAnEnd_IsZero()
    {
        Assert.That(ChromosomeAnalyzer.CalculateArmRatio(0, 100), Is.EqualTo(0));
        Assert.That(ChromosomeAnalyzer.CalculateArmRatio(100, 100), Is.EqualTo(0));
    }

    // Such input is no chromosome. The former 0 was classified as telocentric.
    [TestCase(101, 100)]
    [TestCase(-1, 100)]
    [TestCase(50, 0)]
    [TestCase(0, -5)]
    public void CalculateArmRatio_CentromereOutsideChromosome_Throws(int centromere, int length)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeAnalyzer.CalculateArmRatio(centromere, length));
    }

    [Test]
    public void ClassifyChromosomeByArmRatio_NotFinite()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => ChromosomeAnalyzer.ClassifyChromosomeByArmRatio(double.NaN));
            Assert.That(ChromosomeAnalyzer.ClassifyChromosomeByArmRatio(double.PositiveInfinity), Is.EqualTo("Telocentric"));
        });
    }

    // Levan limits as exact arm lengths, p/q and q/p: 10:17 (r = 1.7), 1:3 (r = 3), 1:7 (r = 7).
    [TestCase(10, 27, "Metacentric")]
    [TestCase(17, 27, "Metacentric")]
    [TestCase(1, 4, "Submetacentric")]
    [TestCase(3, 4, "Submetacentric")]
    [TestCase(1, 8, "Acrocentric")]
    [TestCase(7, 8, "Acrocentric")]
    public void ClassifyChromosomeByArmRatio_ExactLimits(int centromere, int length, string expected)
    {
        for (int scale = 1; scale <= 10_000_000; scale *= 10)
        {
            double ratio = ChromosomeAnalyzer.CalculateArmRatio(centromere * scale, length * scale);
            Assert.That(ChromosomeAnalyzer.ClassifyChromosomeByArmRatio(ratio), Is.EqualTo(expected));
        }
    }

    // Levan, Fredga & Sandberg (1964): r = long/short ≥ 1 → metacentric ≤1.7,
    // submetacentric ≤3.0, subtelocentric <7.0, acrocentric ≥7.0. The method normalises
    // either p/q or q/p input to r ≥ 1. Expected values hand-derived from those thresholds.
    [Test]
    [TestCase(1.0, "Metacentric")]      // r = 1.0
    [TestCase(0.7, "Metacentric")]      // q/p = 1.43 < 1.7
    [TestCase(0.5, "Submetacentric")]   // q/p = 2.0
    [TestCase(0.3, "Subtelocentric")]   // q/p = 3.33
    [TestCase(0.1, "Acrocentric")]      // q/p = 10.0
    [TestCase(1.5, "Metacentric")]      // r = 1.5 < 1.7
    [TestCase(3.0, "Submetacentric")]   // r = 3.0 boundary
    [TestCase(10.0, "Acrocentric")]     // r = 10.0
    public void ClassifyChromosomeByArmRatio_ClassifiesCorrectly(
        double armRatio, string expectedType)
    {
        string result = ChromosomeAnalyzer.ClassifyChromosomeByArmRatio(armRatio);

        Assert.That(result, Is.EqualTo(expectedType));
    }

    [Test]
    public void EstimateCellDivisionsFromTelomereLength_CalculatesCorrectly()
    {
        double divisions = ChromosomeAnalyzer.EstimateCellDivisionsFromTelomereLength(
            currentLength: 10000, birthLength: 15000, lossPerDivision: 50);

        Assert.That(divisions, Is.EqualTo(100));
    }

    [Test]
    public void EstimateCellDivisionsFromTelomereLength_LongerThanBirth_ReturnsZero()
    {
        double divisions = ChromosomeAnalyzer.EstimateCellDivisionsFromTelomereLength(
            currentLength: 20000, birthLength: 15000, lossPerDivision: 50);

        Assert.That(divisions, Is.EqualTo(0));
    }

    [Test]
    public void EstimateCellDivisionsFromTelomereLength_InvalidInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeAnalyzer.EstimateCellDivisionsFromTelomereLength(-1));
            Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeAnalyzer.EstimateCellDivisionsFromTelomereLength(1, birthLength: 0));
            // Without loss the number of divisions is unknown, not zero.
            Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeAnalyzer.EstimateCellDivisionsFromTelomereLength(1, lossPerDivision: 0));
        });
    }

    #endregion

    #region Constants Tests

    [Test]
    public void HumanTelomereRepeat_IsCorrect()
    {
        Assert.That(ChromosomeAnalyzer.HumanTelomereRepeat, Is.EqualTo("TTAGGG"));
    }

    #endregion
    #region Helper Methods

    #endregion
}
