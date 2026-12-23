// ONCO-MSI-001 — Microsatellite Instability (MSI) Detection
// Evidence: docs/Evidence/ONCO-MSI-001-Evidence.md
// TestSpec: tests/TestSpecs/ONCO-MSI-001.md
// Source: Niu B et al. (2014). MSIsensor. Bioinformatics 30(7):1015-1016. https://doi.org/10.1093/bioinformatics/btt755
//         niu-lab/msisensor homo.cpp (tumor-only entropy mode).
//         niu-lab/msisensor2 README (msi score = msi sites / valid sites; MSI-H: score >= 20%).
//         Boland CR et al. (1998). NCI Workshop on MSI. Cancer Res 58(22):5248-5257.

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_DetectMSI_Tests
{
    #region CalculateMSIScore

    // M1 — 5 unstable / 25 valid = 0.20 (MSIsensor2: msi sites / valid sites).
    [Test]
    public void CalculateMSIScore_5over25_Returns0_20()
    {
        double score = OncologyAnalyzer.CalculateMSIScore(5, 25);

        Assert.That(score, Is.EqualTo(0.20).Within(1e-10),
            "MSI score = unstable/valid = 5/25 = 0.20 (MSIsensor2 fraction definition)");
    }

    // M2 — 3 / 12 = 0.25 (exact fraction, not the trivial value).
    [Test]
    public void CalculateMSIScore_3over12_Returns0_25()
    {
        double score = OncologyAnalyzer.CalculateMSIScore(3, 12);

        Assert.That(score, Is.EqualTo(0.25).Within(1e-10),
            "MSI score = 3/12 = 0.25 (MSIsensor2 fraction definition)");
    }

    // M3 — 0 / 25 = 0.0 (no unstable loci).
    [Test]
    public void CalculateMSIScore_ZeroUnstable_ReturnsZero()
    {
        double score = OncologyAnalyzer.CalculateMSIScore(0, 25);

        Assert.That(score, Is.EqualTo(0.0).Within(1e-10),
            "0 unstable / 25 valid = 0.0 (INV-01 lower bound)");
    }

    // M4 — 25 / 25 = 1.0 (INV-01 upper bound).
    [Test]
    public void CalculateMSIScore_AllUnstable_ReturnsOne()
    {
        double score = OncologyAnalyzer.CalculateMSIScore(25, 25);

        Assert.That(score, Is.EqualTo(1.0).Within(1e-10),
            "25/25 = 1.0; MSI score is bounded in [0,1] (INV-01)");
    }

    // S1 — zero valid loci: score u/n undefined (division by zero).
    [Test]
    public void CalculateMSIScore_ZeroValid_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateMSIScore(0, 0),
            "MSI score is undefined with no valid evaluable loci (division by zero)");
    }

    // S2 — unstable > valid is invalid (0 <= unstable <= valid).
    [Test]
    public void CalculateMSIScore_UnstableExceedsValid_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateMSIScore(6, 5),
            "unstable loci cannot exceed valid loci");
    }

    // S3 — negative unstable count is invalid.
    [Test]
    public void CalculateMSIScore_NegativeUnstable_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateMSIScore(-1, 5),
            "unstable loci count must be >= 0");
    }

    #endregion

    #region ClassifyMSIStatus

    // M5 — boundary 0.20 is MSI-High (MSIsensor2 cutoff is inclusive: ">= 20%").
    [Test]
    public void ClassifyMSIStatus_At20Percent_ReturnsMsiHigh()
    {
        OncologyAnalyzer.MsiStatus status = OncologyAnalyzer.ClassifyMSIStatus(0.20);

        Assert.That(status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSI_High),
            "MSIsensor2: msi score >= 20% is MSI-H; the 20% boundary is inclusive");
    }

    // M6 — 0.16 (4/25) is below 20% -> MSS (not High).
    [Test]
    public void ClassifyMSIStatus_Below20Percent_ReturnsMss()
    {
        OncologyAnalyzer.MsiStatus status = OncologyAnalyzer.ClassifyMSIStatus(0.16);

        Assert.That(status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSS),
            "0.16 < 0.20 -> not MSI-H (MSIsensor2 cutoff)");
    }

    // M7 — 0.40 is well above the cutoff -> MSI-High.
    [Test]
    public void ClassifyMSIStatus_At40Percent_ReturnsMsiHigh()
    {
        OncologyAnalyzer.MsiStatus status = OncologyAnalyzer.ClassifyMSIStatus(0.40);

        Assert.That(status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSI_High),
            "0.40 >= 0.20 -> MSI-H (MSIsensor2 cutoff)");
    }

    // M8 — 0.0 is MSS.
    [Test]
    public void ClassifyMSIStatus_Zero_ReturnsMss()
    {
        OncologyAnalyzer.MsiStatus status = OncologyAnalyzer.ClassifyMSIStatus(0.0);

        Assert.That(status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSS),
            "0.0 < 0.20 -> MSS");
    }

    // M5b — just below the 20% boundary (0.19999) is MSS: the cutoff is ">= 20%", so a value
    // strictly below 0.20 must NOT be MSI-H. This guards against an off-by-epsilon (> vs >=) regression.
    [Test]
    public void ClassifyMSIStatus_JustBelow20Percent_ReturnsMss()
    {
        OncologyAnalyzer.MsiStatus status = OncologyAnalyzer.ClassifyMSIStatus(0.19999);

        Assert.That(status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSS),
            "0.19999 < 0.20 -> MSS (MSIsensor2 cutoff 'msi score >= 20%')");
    }

    // M7b — upper bound score 1.0 is a valid input and is MSI-H (>= 0.20).
    [Test]
    public void ClassifyMSIStatus_One_ReturnsMsiHigh()
    {
        OncologyAnalyzer.MsiStatus status = OncologyAnalyzer.ClassifyMSIStatus(1.0);

        Assert.That(status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSI_High),
            "1.0 >= 0.20 -> MSI-H; score == 1.0 is a valid in-range input (INV-01 upper bound)");
    }

    // S4 — score outside [0,1] or non-finite throws (each guarded branch: >1, <0, NaN, +Inf, -Inf).
    [Test]
    public void ClassifyMSIStatus_InvalidScore_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyMSIStatus(1.5),
                "score > 1 is invalid");
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyMSIStatus(-0.1),
                "score < 0 is invalid");
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyMSIStatus(double.NaN),
                "NaN score is invalid");
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyMSIStatus(double.PositiveInfinity),
                "+Infinity score is invalid (non-finite)");
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyMSIStatus(double.NegativeInfinity),
                "-Infinity score is invalid (non-finite)");
        });
    }

    #endregion

    #region ClassifyBethesdaPanel

    // M9 — 0 of 5 markers unstable -> MSS (Boland 1998).
    [Test]
    public void ClassifyBethesdaPanel_ZeroOf5_ReturnsMss()
    {
        OncologyAnalyzer.MsiStatus status = OncologyAnalyzer.ClassifyBethesdaPanel(0, 5);

        Assert.That(status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSS),
            "Boland 1998: no marker unstable -> MSS");
    }

    // M10 — exactly 1 of 5 markers unstable -> MSI-L (Boland 1998).
    [Test]
    public void ClassifyBethesdaPanel_OneOf5_ReturnsMsiLow()
    {
        OncologyAnalyzer.MsiStatus status = OncologyAnalyzer.ClassifyBethesdaPanel(1, 5);

        Assert.That(status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSI_Low),
            "Boland 1998: only one of five markers unstable -> MSI-L");
    }

    // M11 — 2 of 5 markers unstable -> MSI-H (Boland 1998: >= 2/5).
    [Test]
    public void ClassifyBethesdaPanel_TwoOf5_ReturnsMsiHigh()
    {
        OncologyAnalyzer.MsiStatus status = OncologyAnalyzer.ClassifyBethesdaPanel(2, 5);

        Assert.That(status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSI_High),
            "Boland 1998: two or more of five markers unstable -> MSI-H");
    }

    // M12 — 5 of 5 markers unstable -> MSI-H.
    [Test]
    public void ClassifyBethesdaPanel_AllOf5_ReturnsMsiHigh()
    {
        OncologyAnalyzer.MsiStatus status = OncologyAnalyzer.ClassifyBethesdaPanel(5, 5);

        Assert.That(status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSI_High),
            "Boland 1998: all markers unstable -> MSI-H");
    }

    // C1 — larger panel, 4 of 10 unstable (>=2) -> MSI-H (Boland count rule).
    [Test]
    public void ClassifyBethesdaPanel_FourOf10_ReturnsMsiHigh()
    {
        OncologyAnalyzer.MsiStatus status = OncologyAnalyzer.ClassifyBethesdaPanel(4, 10);

        Assert.That(status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSI_High),
            "Boland 1998 count rule: >= 2 unstable markers -> MSI-H");
    }

    // S5 — invalid Bethesda inputs throw.
    [Test]
    public void ClassifyBethesdaPanel_InvalidInputs_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyBethesdaPanel(3, 2),
                "unstable > total is invalid");
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyBethesdaPanel(-1, 5),
                "negative unstable is invalid");
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyBethesdaPanel(1, 0),
                "total markers must be > 0");
        });
    }

    #endregion

    #region DetectMSI

    // M13 — 6 unstable / 20 valid = 0.30 >= 0.20 -> MSI-High end-to-end.
    [Test]
    public void DetectMSI_6Unstable20Total_ReturnsScore0_30AndMsiHigh()
    {
        bool[] flags = MakeFlags(unstable: 6, total: 20);

        OncologyAnalyzer.MsiResult result = OncologyAnalyzer.DetectMSI(flags);

        Assert.Multiple(() =>
        {
            Assert.That(result.UnstableLoci, Is.EqualTo(6), "6 unstable flags counted");
            Assert.That(result.TotalLoci, Is.EqualTo(20), "20 valid loci counted");
            Assert.That(result.Score, Is.EqualTo(0.30).Within(1e-10),
                "MSI score = 6/20 = 0.30 (MSIsensor2 fraction)");
            Assert.That(result.Status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSI_High),
                "0.30 >= 0.20 -> MSI-H (MSIsensor2 cutoff)");
        });
    }

    // M14 — 2 unstable / 20 valid = 0.10 < 0.20 -> MSS end-to-end.
    [Test]
    public void DetectMSI_2Unstable20Total_ReturnsScore0_10AndMss()
    {
        bool[] flags = MakeFlags(unstable: 2, total: 20);

        OncologyAnalyzer.MsiResult result = OncologyAnalyzer.DetectMSI(flags);

        Assert.Multiple(() =>
        {
            Assert.That(result.Score, Is.EqualTo(0.10).Within(1e-10),
                "MSI score = 2/20 = 0.10 (MSIsensor2 fraction)");
            Assert.That(result.Status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSS),
                "0.10 < 0.20 -> MSS");
        });
    }

    // S6 — null flags throws.
    [Test]
    public void DetectMSI_Null_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.DetectMSI(null!),
            "null per-locus flags is a guard violation");
    }

    // S7 — empty flags throws (no valid loci -> undefined score).
    [Test]
    public void DetectMSI_Empty_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.DetectMSI(Array.Empty<bool>()),
            "no valid loci -> MSI score undefined");
    }

    #endregion

    #region Sourced constants

    // Lock the source-backed thresholds so a silent constant change is caught.
    // MSIsensor2 README: "msi high: msi score >= 20%". Boland 1998: MSI-H >=2/5, MSI-L exactly 1/5.
    [Test]
    public void Constants_MatchSources()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.MsiHighScoreThreshold, Is.EqualTo(0.20).Within(1e-12),
                "MSIsensor2 recommended cutoff is 20% (>=)");
            Assert.That(OncologyAnalyzer.BethesdaMsiHighMarkerCount, Is.EqualTo(2),
                "Boland 1998: >=2 of 5 markers -> MSI-H");
            Assert.That(OncologyAnalyzer.BethesdaMsiLowMarkerCount, Is.EqualTo(1),
                "Boland 1998: exactly 1 of 5 markers -> MSI-L");
        });
    }

    #endregion

    #region Large Bethesda panels (> 5 markers)

    // NCI workshop (Boland 1998) "30-40%" rule, quoted with the 30% bound by doi:10.1038/sj.bjc.6602534;
    // the absolute >=2 rule applies to the 5-marker reference panel only.
    [TestCase(0, 20, OncologyAnalyzer.MsiStatus.MSS)]
    [TestCase(2, 20, OncologyAnalyzer.MsiStatus.MSI_Low)]   // 10% (previously misreported as MSI-H)
    [TestCase(5, 20, OncologyAnalyzer.MsiStatus.MSI_Low)]   // 25%
    [TestCase(6, 20, OncologyAnalyzer.MsiStatus.MSI_High)]  // 30%, inclusive
    [TestCase(2, 6, OncologyAnalyzer.MsiStatus.MSI_High)]   // 33%
    [TestCase(1, 6, OncologyAnalyzer.MsiStatus.MSI_Low)]
    public void ClassifyBethesdaPanel_LargePanel_UsesFraction(int unstable, int total, OncologyAnalyzer.MsiStatus expected)
    {
        Assert.That(OncologyAnalyzer.ClassifyBethesdaPanel(unstable, total), Is.EqualTo(expected));
    }

    // Umar et al. 2004 (citing Dietmaier 1997): MSI-H >= 40%, MSI-L < 40%.
    [Test]
    public void ClassifyBethesdaPanel_LargePanel_FortyPercentCutoff()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.ClassifyBethesdaPanel(7, 20, 0.40), Is.EqualTo(OncologyAnalyzer.MsiStatus.MSI_Low));
            Assert.That(OncologyAnalyzer.ClassifyBethesdaPanel(8, 20, 0.40), Is.EqualTo(OncologyAnalyzer.MsiStatus.MSI_High));
            Assert.That(OncologyAnalyzer.BethesdaLargePanelMsiHighFraction, Is.EqualTo(0.30));
            Assert.That(OncologyAnalyzer.BethesdaReferencePanelSize, Is.EqualTo(5));
        });
    }

    [TestCase(0.0)]
    [TestCase(1.01)]
    [TestCase(double.NaN)]
    public void ClassifyBethesdaPanel_InvalidFraction_Throws(double fraction)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ClassifyBethesdaPanel(1, 10, fraction));
    }

    #endregion

    #region Paired MSIsensor test from length histograms

    // Reference values: statistic/df/p from scipy.stats.chi2_contingency(correction=False); difference from
    // niu-lab/msisensor DistanceBetweenTwo compiled from source (element i = reads with i+1 repeat units).
    private static OncologyAnalyzer.MsiLocusHistogram Locus(string id, int[] normal, int[] tumor) => new(id, normal, tumor);

    private static readonly OncologyAnalyzer.MsiLocusHistogram Shifted =
        Locus("L1", [0, 0, 0, 0, 30, 10], [0, 0, 10, 20, 8, 2]);
    private static readonly OncologyAnalyzer.MsiLocusHistogram Stable =
        Locus("L2", [0, 0, 0, 2, 38, 10], [0, 0, 0, 3, 36, 11]);
    private static readonly OncologyAnalyzer.MsiLocusHistogram Contracted =
        Locus("L3", [0, 0, 0, 0, 25, 5], [0, 0, 0, 12, 16, 2]);

    [Test]
    public void DetectMSIFromLengthDistributions_MatchesReferenceValues()
    {
        var lowCoverage = Locus("L4", [0, 0, 5, 10], [0, 0, 0, 30]); // normal 15 < 20 reads

        var result = OncologyAnalyzer.DetectMSIFromLengthDistributions([Shifted, Stable, Contracted, lowCoverage]);

        var l = result.Loci;
        Assert.Multiple(() =>
        {
            Assert.That(l[0].ChiSquare, Is.EqualTo(48.07017543859649).Within(1e-12));
            Assert.That(l[0].DegreesOfFreedom, Is.EqualTo(3));
            Assert.That(l[0].PValue, Is.EqualTo(2.0575014131956927e-10).Within(1e-21));
            Assert.That(l[0].Difference, Is.EqualTo(0.8571428571428571).Within(1e-12));
            Assert.That(l[0].Fdr, Is.EqualTo(3 * 2.0575014131956927e-10).Within(1e-20));
            Assert.That(l[1].ChiSquare, Is.EqualTo(0.3016731016731017).Within(1e-12));
            Assert.That(l[1].PValue, Is.EqualTo(0.859988251532557).Within(1e-12));
            Assert.That(l[1].Difference, Is.EqualTo(0.076923076923076983).Within(1e-12));
            Assert.That(l[2].ChiSquare, Is.EqualTo(15.261324041811847).Within(1e-12));
            Assert.That(l[2].PValue, Is.EqualTo(0.00048533944710119813).Within(1e-15));
            Assert.That(l[2].Difference, Is.EqualTo(0.5714285714285714).Within(1e-12));
            Assert.That(l.Select(x => x.IsUnstable), Is.EqualTo(new[] { true, false, true, false }));
            Assert.That(l[3].IsEvaluated, Is.False);
            Assert.That(l[3].NormalCoverage, Is.EqualTo(15));
            Assert.That(result.Summary.UnstableLoci, Is.EqualTo(2));
            Assert.That(result.Summary.TotalLoci, Is.EqualTo(3), "uncovered loci are not valid sites");
            Assert.That(result.Summary.Score, Is.EqualTo(2.0 / 3.0).Within(1e-12));
            Assert.That(result.Summary.Status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSI_High));
        });
    }

    // MSIsensor's approximate chi-square integral returns 1e-14 ("unstable") for this near-identical pair;
    // the exact upper tail (scipy: chi2 0.010024422558143287, df 9, p 0.9999999999991499) is used instead.
    [Test]
    public void DetectMSIFromLengthDistributions_NearIdenticalManyBins_IsStable()
    {
        var locus = Locus("q", [1, 1, 1, 1, 1, 1, 1, 1, 30, 40], [1, 1, 1, 1, 1, 1, 1, 1, 31, 40]);

        var result = OncologyAnalyzer.DetectMSIFromLengthDistributions([locus]);

        Assert.That(result.Loci[0].ChiSquare, Is.EqualTo(0.010024422558143287).Within(1e-12));
        Assert.That(result.Loci[0].PValue, Is.EqualTo(0.9999999999991499).Within(1e-12));
        Assert.That(result.Summary.Status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSS));
    }

    // msisensor -z 1: the lower-coverage histogram is scaled up and truncated ([0,0,0,0,30,10] -> ×4.5).
    [Test]
    public void DetectMSIFromLengthDistributions_CoverageNormalization()
    {
        var locus = Locus("n", [0, 0, 0, 0, 30, 10], [0, 0, 0, 0, 100, 80]);

        var raw = OncologyAnalyzer.DetectMSIFromLengthDistributions([locus]).Loci[0];
        var normalized = OncologyAnalyzer.DetectMSIFromLengthDistributions(
            [locus], new() { NormalizeCoverage = true }).Loci[0];

        Assert.Multiple(() =>
        {
            Assert.That(raw.ChiSquare, Is.EqualTo(5.118708452041784).Within(1e-12));
            Assert.That(raw.PValue, Is.EqualTo(0.023669226656259847).Within(1e-12));
            Assert.That(normalized.ChiSquare, Is.EqualTo(15.01276595744681).Within(1e-12));
            Assert.That(normalized.PValue, Is.EqualTo(0.00010678635428978778).Within(1e-15));
            Assert.That(normalized.Difference, Is.EqualTo(raw.Difference), "difference uses raw counts");
            Assert.That(normalized.NormalCoverage, Is.EqualTo(40));
        });
    }

    // p = 0.0319 and 0.0455: MSIsensor tests each p·N/rank alone (0.0638 fails, 0.0455 passes);
    // BH step-up (scipy false_discovery_control) rejects both.
    [Test]
    public void DetectMSIFromLengthDistributions_FdrMethods()
    {
        OncologyAnalyzer.MsiLocusHistogram[] loci = [Locus("a", [50, 50], [35, 65]), Locus("b", [50, 50], [36, 64])];

        var sensor = OncologyAnalyzer.DetectMSIFromLengthDistributions(loci);
        var bh = OncologyAnalyzer.DetectMSIFromLengthDistributions(
            loci, new() { FdrMethod = OncologyAnalyzer.MsiFdrMethod.BenjaminiHochberg });

        Assert.Multiple(() =>
        {
            Assert.That(sensor.Loci[0].Fdr, Is.EqualTo(2 * 0.03190525523659659).Within(1e-12));
            Assert.That(sensor.Loci.Select(x => x.IsUnstable), Is.EqualTo(new[] { false, true }));
            Assert.That(bh.Summary.UnstableLoci, Is.EqualTo(2));
            Assert.That(bh.Loci[0].Fdr, Is.EqualTo(0.04554434264935725).Within(1e-12));
        });
    }

    // Niu et al. 2014: paired cohort separated at MSIsensor score 3.5 (%).
    [TestCase(24, OncologyAnalyzer.MsiStatus.MSI_High)] // 1/25 = 4%
    [TestCase(29, OncologyAnalyzer.MsiStatus.MSS)]      // 1/30 = 3.3%
    public void DetectMSIFromLengthDistributions_PairedCutoff(int stableLoci, OncologyAnalyzer.MsiStatus expected)
    {
        var loci = Enumerable.Repeat(Stable, stableLoci).Append(Shifted);

        var result = OncologyAnalyzer.DetectMSIFromLengthDistributions(loci);

        Assert.That(result.Summary.UnstableLoci, Is.EqualTo(1));
        Assert.That(result.Summary.Status, Is.EqualTo(expected));
        Assert.That(OncologyAnalyzer.MsiSensorPairedScoreThreshold, Is.EqualTo(0.035));
    }

    [Test]
    public void DetectMSIFromLengthDistributions_InvalidInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.DetectMSIFromLengthDistributions(null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.DetectMSIFromLengthDistributions([]));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.DetectMSIFromLengthDistributions([Locus("low", [5], [5])]));
            Assert.Throws<ArgumentException>(
                () => OncologyAnalyzer.DetectMSIFromLengthDistributions([Locus("neg", [-1, 30], [30])]));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.DetectMSIFromLengthDistributions([Stable], new() { MinimumCoverage = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.DetectMSIFromLengthDistributions([Stable], new() { FdrThreshold = 1.5 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.DetectMSIFromLengthDistributions([Stable], new() { MsiHighScoreThreshold = -0.1 }));
        });
    }

    #endregion

    #region DetectMSITumorOnly

    private static OncologyAnalyzer.MsiLocusHistogram TumorLocus(params int[] counts) => new("t", [], counts);

    // Expected coverage, entropy and calls: DisTumorSomatic + Comentropy of niu-lab/msisensor homo.cpp,
    // compiled with g++ and run on these histograms (20012 histograms agree bit for bit).
    [TestCase(new[] { 0, 0, 0, 0, 1, 38 }, 39, 0.0, false)]                  // bin with 1 read dropped
    [TestCase(new[] { 0, 0, 0, 0, 17, 22, 1 }, 40, 0.34245312020791779, true)]
    [TestCase(new[] { 2, 10, 10, 1 }, 23, 0.34657359027997264, true)]        // noise bins dropped, ln2/2
    [TestCase(new[] { 0, 1, 2, 3, 5, 12, 9, 2, 1 }, 35, 0.31650561765474949, true)]
    [TestCase(new[] { 10, 10 }, 20, 0.34657359027997264, true)]
    [TestCase(new[] { 7, 7, 7 }, 21, 0.36620409622270317, true)]             // ln3/3
    [TestCase(new[] { 4, 4, 4, 4, 4 }, 20, 0.3218875824868201, true)]        // ln5/5
    [TestCase(new[] { 4, 4, 4, 4, 4, 4 }, 24, 0.2986265782046758, false)]    // ln6/6 < 0.3
    [TestCase(new[] { 17, 3 }, 20, 0.21135454390299543, false)]
    [TestCase(new[] { 2, 2, 2, 2, 2, 2, 2, 2, 2, 2 }, 20, 0.0, false)]       // every bin below 3 reads
    public void DetectMSITumorOnly_PerLocusEntropy_MatchesMsiSensor(
        int[] counts, int coverage, double entropy, bool unstable)
    {
        var locus = OncologyAnalyzer.DetectMSITumorOnly([TumorLocus(counts)]).Loci[0];

        Assert.Multiple(() =>
        {
            Assert.That(locus.TumorCoverage, Is.EqualTo(coverage));
            Assert.That(locus.IsEvaluated, Is.True);
            Assert.That(locus.NormalizedEntropy, Is.EqualTo(entropy).Within(1e-15));
            Assert.That(locus.IsUnstable, Is.EqualTo(unstable));
        });
    }

    [Test]
    public void DetectMSITumorOnly_ScoreExcludesLowCoverageAndReportsNoStatusByDefault()
    {
        var result = OncologyAnalyzer.DetectMSITumorOnly(
            [TumorLocus(10, 10), TumorLocus(19), TumorLocus(17, 3), TumorLocus(38), TumorLocus(7, 7, 7)]);

        Assert.Multiple(() =>
        {
            Assert.That(result.UnstableLoci, Is.EqualTo(2));
            Assert.That(result.TotalLoci, Is.EqualTo(4));
            Assert.That(result.Score, Is.EqualTo(0.5));
            Assert.That(result.Status, Is.Null);
            Assert.That(result.Loci.Select(x => x.IsEvaluated), Is.EqualTo(new[] { true, false, true, true, true }));
            Assert.That(result.Loci[1].NormalizedEntropy, Is.NaN);
            Assert.That(result.Loci[0].RetainedBins, Is.EqualTo(2));
        });
    }

    [Test]
    public void DetectMSITumorOnly_Options_AreApplied()
    {
        OncologyAnalyzer.MsiLocusHistogram[] loci = [TumorLocus(17, 3), TumorLocus(8, 7)];

        var lowCoverage = OncologyAnalyzer.DetectMSITumorOnly(loci, new() { MinimumCoverage = 15, ComentropyThreshold = 0.2 });
        var high = OncologyAnalyzer.DetectMSITumorOnly(
            loci, new() { MinimumCoverage = 15, TumorOnlyMsiHighScoreThreshold = 0.5 });
        var mss = OncologyAnalyzer.DetectMSITumorOnly(
            loci, new() { MinimumCoverage = 15, TumorOnlyMsiHighScoreThreshold = 0.6 });

        Assert.Multiple(() =>
        {
            Assert.That(lowCoverage.UnstableLoci, Is.EqualTo(2));
            Assert.That(high.Score, Is.EqualTo(0.5));
            Assert.That(high.Status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSI_High));
            Assert.That(mss.Status, Is.EqualTo(OncologyAnalyzer.MsiStatus.MSS));
            Assert.That(OncologyAnalyzer.MsiSensorComentropyThreshold, Is.EqualTo(0.3));
            Assert.That(OncologyAnalyzer.MsiSensorTumorOnlyMinimumBinReads, Is.EqualTo(3));
        });
    }

    [Test]
    public void DetectMSITumorOnly_InvalidInput_Throws()
    {
        OncologyAnalyzer.MsiLocusHistogram[] ok = [TumorLocus(10, 10)];
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.DetectMSITumorOnly(null!));
            Assert.Throws<ArgumentNullException>(
                () => OncologyAnalyzer.DetectMSITumorOnly([new OncologyAnalyzer.MsiLocusHistogram("n", [], null!)]));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.DetectMSITumorOnly([]));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.DetectMSITumorOnly([TumorLocus(19)]));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.DetectMSITumorOnly([TumorLocus(-1, 30)]));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.DetectMSITumorOnly(ok, new() { MinimumCoverage = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.DetectMSITumorOnly(ok, new() { ComentropyThreshold = double.NaN }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.DetectMSITumorOnly(ok, new() { TumorOnlyMsiHighScoreThreshold = 1.5 }));
        });
    }

    #endregion

    #region Helpers

    private static bool[] MakeFlags(int unstable, int total)
    {
        var flags = new bool[total];
        for (int i = 0; i < unstable; i++)
        {
            flags[i] = true;
        }

        return flags;
    }

    #endregion
}
