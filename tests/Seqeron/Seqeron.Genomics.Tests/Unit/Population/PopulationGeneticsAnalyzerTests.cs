namespace Seqeron.Genomics.Tests.Unit.Population;

[TestFixture]
public class PopulationGeneticsAnalyzerTests
{
    // Note: Allele Frequency tests (POP-FREQ-001) have been moved to
    // PopulationGeneticsAnalyzer_AlleleFrequency_Tests.cs

    // Note: Diversity Statistics tests (POP-DIV-001) have been moved to
    // PopulationGeneticsAnalyzer_Diversity_Tests.cs

    // Note: Hardy-Weinberg tests (POP-HW-001) have been moved to
    // PopulationGeneticsAnalyzer_HardyWeinberg_Tests.cs

    // Note: F-Statistics tests (POP-FST-001) have been moved to
    // PopulationGeneticsAnalyzer_FStatistics_Tests.cs

    // Note: Linkage Disequilibrium tests (POP-LD-001) have been moved to
    // PopulationGeneticsAnalyzer_LinkageDisequilibrium_Tests.cs

    #region Selection Tests

    [Test]
    public void CalculateIHS_BalancedEHH_ReturnsNearZero()
    {
        var ehh0 = new List<double> { 1.0, 0.8, 0.5, 0.2, 0.1 };
        var ehh1 = new List<double> { 1.0, 0.8, 0.5, 0.2, 0.1 };
        var positions = new List<int> { 0, 1000, 2000, 3000, 4000 };

        double ihs = PopulationGeneticsAnalyzer.CalculateIHS(ehh0, ehh1, positions);

        Assert.That(Math.Abs(ihs), Is.LessThan(0.1));
    }

    [Test]
    public void CalculateIHS_ExtendedDerived_ReturnsPositive()
    {
        var ehh0 = new List<double> { 1.0, 0.5, 0.1, 0.05, 0.01 }; // Rapid decay
        var ehh1 = new List<double> { 1.0, 0.9, 0.8, 0.7, 0.6 };   // Extended
        var positions = new List<int> { 0, 1000, 2000, 3000, 4000 };

        double ihs = PopulationGeneticsAnalyzer.CalculateIHS(ehh0, ehh1, positions);

        Assert.That(ihs, Is.GreaterThan(0));
    }

    [Test]
    public void ScanForSelection_NegativeTajimaD_DetectsSignal()
    {
        var regions = new List<(string, int, int, double, double, double)>
        {
            ("Region1", 0, 10000, -2.5, 0.1, 0.5) // Significant Tajima's D
        };

        var signals = PopulationGeneticsAnalyzer.ScanForSelection(
            regions, tajimaDThreshold: -2.0).ToList();

        Assert.That(signals, Has.Count.GreaterThanOrEqualTo(1));
        Assert.That(signals.Any(s => s.TestType == "TajimasD"), Is.True);
    }

    /// <summary>
    /// The two-sided normal tail of the signal p-value goes through <c>StatisticsHelper.Erfc</c>:
    /// 2·scipy.stats.norm.sf(10) = 1.5239706048320995e-23 (the former 2·(1 − Φ) gave 0).
    /// </summary>
    [Test]
    public void ScanForSelection_ExtremeScore_PValueDoesNotCancelToZero()
    {
        var regions = new List<(string, int, int, double, double, double)> { ("R", 0, 1, -10.0, 0.0, 0.0) };

        var signal = PopulationGeneticsAnalyzer.ScanForSelection(regions).Single();

        Assert.That(signal.PValue, Is.EqualTo(1.5239706048320995e-23).Within(1e-33));
    }

    [Test]
    public void ScanForSelection_HighFst_DetectsSignal()
    {
        var regions = new List<(string, int, int, double, double, double)>
        {
            ("Region1", 0, 10000, 0, 0.5, 0) // High Fst
        };

        var signals = PopulationGeneticsAnalyzer.ScanForSelection(
            regions, fstThreshold: 0.25).ToList();

        Assert.That(signals.Any(s => s.TestType == "Fst"), Is.True);
    }

    [Test]
    public void ScanForSelection_NoSignificantSignals_ReturnsEmpty()
    {
        var regions = new List<(string, int, int, double, double, double)>
        {
            ("Region1", 0, 10000, 0, 0.1, 0.5) // All neutral
        };

        var signals = PopulationGeneticsAnalyzer.ScanForSelection(regions).ToList();

        Assert.That(signals, Is.Empty);
    }

    #endregion

    // Ancestry Analysis tests moved to the canonical unit file
    // PopulationGeneticsAnalyzer_EstimateAncestry_Tests.cs (POP-ANCESTRY-001).

    // Inbreeding (ROH / F_ROH) tests moved to the canonical unit file
    // PopulationGeneticsAnalyzer_FindROH_Tests.cs (POP-ROH-001).

    #region Edge Cases Tests

    // Note: Diversity edge cases (CalculateNucleotideDiversity, CalculateWattersonTheta,
    // CalculateTajimasD) have been moved to PopulationGeneticsAnalyzer_Diversity_Tests.cs

    // Note: CalculateFst edge case tests (POP-FST-001) have been moved to
    // PopulationGeneticsAnalyzer_FStatistics_Tests.cs

    // Note: CalculateLD and FindHaplotypeBlocks edge case tests (POP-LD-001) have been moved to
    // PopulationGeneticsAnalyzer_LinkageDisequilibrium_Tests.cs

    // A single point has no area: the integration is undefined and must not be answered with a fabricated 0.
    [Test]
    public void CalculateIHS_InsufficientData_Throws()
    {
        Assert.That(() => PopulationGeneticsAnalyzer.CalculateIHS(
                new List<double> { 1.0 }, new List<double> { 1.0 }, new List<int> { 0 }),
            NUnit.Framework.Throws.TypeOf<ArgumentException>());
    }

    [Test]
    public void CalculateIHS_InvalidCurves_Throw()
    {
        var one = new List<double> { 1.0, 0.5 };
        var pos = new List<int> { 0, 10 };
        Assert.Multiple(() =>
        {
            Assert.That(() => PopulationGeneticsAnalyzer.CalculateIHS(one, new List<double> { 1.0 }, pos),
                NUnit.Framework.Throws.TypeOf<ArgumentException>(), "length mismatch");
            Assert.That(() => PopulationGeneticsAnalyzer.CalculateIHS(one, new List<double> { 1.0, 1.5 }, pos),
                NUnit.Framework.Throws.TypeOf<ArgumentException>(), "EHH > 1");
            Assert.That(() => PopulationGeneticsAnalyzer.CalculateIHS(one, new List<double> { 1.0, double.NaN }, pos),
                NUnit.Framework.Throws.TypeOf<ArgumentException>(), "EHH NaN");
            Assert.That(() => PopulationGeneticsAnalyzer.CalculateIHS(one, one, new List<int> { 10, 0 }),
                NUnit.Framework.Throws.TypeOf<ArgumentException>(), "decreasing positions");
            Assert.That(() => PopulationGeneticsAnalyzer.CalculateIHS(null!, one, pos),
                NUnit.Framework.Throws.TypeOf<ArgumentNullException>());
        });
    }

    // Zero area under a curve: ln(iHH_D/iHH_A) is undefined (scikit-allel NaN/inf, rehh NA), not 0.
    [Test]
    public void CalculateIHS_ZeroArea_IsNaN()
    {
        double ihs = PopulationGeneticsAnalyzer.CalculateIHS(
            new List<double> { 0.0, 0.0 }, new List<double> { 1.0, 1.0 }, new List<int> { 0, 10 });

        Assert.That(ihs, Is.NaN);
    }

    // Worked value: iHH_A = ½(1+0.5)·1000 = 750, iHH_D = ½(1+1)·1000 = 1000 ⇒ ln(1000/750); selscan /
    // scikit-allel sign (derived over ancestral) of this overload.
    [Test]
    public void CalculateIHS_Curves_WorkedValue()
    {
        double ihs = PopulationGeneticsAnalyzer.CalculateIHS(
            new List<double> { 1.0, 0.5 }, new List<double> { 1.0, 1.0 }, new List<int> { 0, 1000 });

        Assert.That(ihs, Is.EqualTo(Math.Log(1000.0 / 750.0)).Within(1e-12));
    }

    /// <summary>
    /// A bare Fst has no sourced null distribution: the signal carries NaN instead of the former z = 10·Fst
    /// "p-value". Tajima's D and iHS use the normal tail 2·Φ(−|z|) (pegas tajima.test P.normal; rehh
    /// ihh2ihs LOGPVALUE): scipy 2·norm.sf(2.5) = 0.012419330651552318.
    /// </summary>
    [Test]
    public void ScanForSelection_PValues_FstIsNaN_OthersNormalTail()
    {
        var regions = new List<(string, int, int, double, double, double)> { ("R", 0, 1, -2.5, 0.5, 2.5) };

        var signals = PopulationGeneticsAnalyzer.ScanForSelection(regions).ToDictionary(s => s.TestType);

        Assert.Multiple(() =>
        {
            Assert.That(signals["Fst"].PValue, Is.NaN);
            Assert.That(signals["TajimasD"].PValue, Is.EqualTo(0.012419330651552318).Within(1e-15));
            Assert.That(signals["iHS"].PValue, Is.EqualTo(0.012419330651552318).Within(1e-15));
        });
    }

    #endregion
}
