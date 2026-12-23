// ONCO-MRD-001 — Minimal/Molecular Residual Disease Detection
// Evidence: docs/Evidence/ONCO-MRD-001-Evidence.md
// TestSpec: tests/TestSpecs/ONCO-MRD-001.md
// Source: Reinert et al. (2019). JAMA Oncol 5(8):1124-1131 (tumour-informed MRD; ≥2 of tracked SNVs => positive).
//         Natera Signatera white paper (2020): 16 tracked SNVs; "at least two" => ctDNA-positive; p = 1 - e^(-nfm).
//         Wan et al. (2020). Sci Transl Med 12(548):eaaz8084 (INVAR integrated mutant allele fraction / IMAF).
//         Quoted positivity rule: PMC9265001 Table 1.
//         INVAR2 reference impl (nrlab-CRUK/INVAR2): R/shared/detectionFunctions.R (calc_log_likelihood,
//         estimate_p_EM, calc_likelihood_ratio) and R/4_detection/generalisedLikelihoodRatioTest.R
//         (calculateIMAFv2) — exact GLRT / background-subtraction / AF-weighting formulas for EstimateInvarSignal.

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_DetectMRD_Tests
{
    // Helper: a tracked marker with given plasma alt/total reads. Position/alleles are display-only here.
    private static OncologyAnalyzer.TumorMarker Marker(int altReads, int totalReads) =>
        new("1", 100, "A", "T", altReads, totalReads);

    #region DetectMRD

    // M1 — Reinert 2019 / PMC9265001 Table 1: >=2 detected of the tracked variants => ctDNA-positive.
    [Test]
    public void DetectMRD_TwoOfThreeDetected_PositiveCall()
    {
        // Arrange: 3-marker panel, two with mutant reads (detected), one without.
        var panel = new[] { Marker(5, 200), Marker(3, 200), Marker(0, 200) };

        // Act
        OncologyAnalyzer.MrdResult result = OncologyAnalyzer.DetectMRD(panel);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.DetectedVariantCount, Is.EqualTo(2),
                "Two markers have alt reads >= 1, so two are detected.");
            Assert.That(result.Status, Is.EqualTo(OncologyAnalyzer.MrdStatus.Positive),
                "2 detected >= threshold 2 => MRD-positive (Reinert 2019; PMC9265001 Table 1).");
        });
    }

    // M2 — exactly 1 detected is BELOW the >=2 rule => MRD-negative (documented corner case).
    [Test]
    public void DetectMRD_OneOfThreeDetected_NegativeCall()
    {
        var panel = new[] { Marker(4, 200), Marker(0, 200), Marker(0, 200) };

        OncologyAnalyzer.MrdResult result = OncologyAnalyzer.DetectMRD(panel);

        Assert.Multiple(() =>
        {
            Assert.That(result.DetectedVariantCount, Is.EqualTo(1),
                "Only one marker has alt reads => one detected.");
            Assert.That(result.Status, Is.EqualTo(OncologyAnalyzer.MrdStatus.Negative),
                "1 detected < threshold 2 => MRD-negative (a single variant is not a positive call).");
        });
    }

    // M3 — no markers detected => MRD-negative.
    [Test]
    public void DetectMRD_ZeroDetected_NegativeCall()
    {
        var panel = new[] { Marker(0, 200), Marker(0, 150), Marker(0, 180) };

        OncologyAnalyzer.MrdResult result = OncologyAnalyzer.DetectMRD(panel);

        Assert.Multiple(() =>
        {
            Assert.That(result.DetectedVariantCount, Is.EqualTo(0), "No marker has alt reads.");
            Assert.That(result.Status, Is.EqualTo(OncologyAnalyzer.MrdStatus.Negative),
                "0 detected < 2 => MRD-negative.");
            Assert.That(result.IntegratedMutantAlleleFraction, Is.EqualTo(0.0).Within(1e-12),
                "IMAF = 0/Sigma(total) = 0 when no alt reads.");
        });
    }

    // M4 — all 3 detected => MRD-positive, detected count = panel size.
    [Test]
    public void DetectMRD_ThreeOfThreeDetected_PositiveCall()
    {
        var panel = new[] { Marker(5, 200), Marker(3, 200), Marker(2, 200) };

        OncologyAnalyzer.MrdResult result = OncologyAnalyzer.DetectMRD(panel);

        Assert.Multiple(() =>
        {
            Assert.That(result.DetectedVariantCount, Is.EqualTo(3), "All three markers have alt reads.");
            Assert.That(result.TrackedVariantCount, Is.EqualTo(3), "Panel size is 3.");
            Assert.That(result.Status, Is.EqualTo(OncologyAnalyzer.MrdStatus.Positive),
                "3 detected >= 2 => MRD-positive.");
        });
    }

    // M5 — Signatera tracks 16 patient-specific SNVs; TrackedVariantCount reports panel size.
    [Test]
    public void DetectMRD_SixteenMarkers_ReportsTrackedCount()
    {
        // 16 markers: first two detected, rest undetected => positive with detected=2, tracked=16.
        var panel = new List<OncologyAnalyzer.TumorMarker> { Marker(3, 1000), Marker(2, 1000) };
        for (int i = 0; i < 14; i++)
        {
            panel.Add(Marker(0, 1000));
        }

        OncologyAnalyzer.MrdResult result = OncologyAnalyzer.DetectMRD(panel);

        Assert.Multiple(() =>
        {
            Assert.That(result.TrackedVariantCount, Is.EqualTo(16),
                "Signatera panel tracks 16 patient-specific SNVs (white paper).");
            Assert.That(result.DetectedVariantCount, Is.EqualTo(2), "Two markers detected.");
            Assert.That(result.Status, Is.EqualTo(OncologyAnalyzer.MrdStatus.Positive),
                "2 of 16 detected => MRD-positive.");
        });
    }

    // M6 — IMAF = depth-weighted (read-pooled) mean VAF across loci (Wan 2020): (3+1+0)/(200+150+180)=4/530.
    [Test]
    public void DetectMRD_ImafWorkedExample_DepthWeightedMeanVaf()
    {
        var panel = new[] { Marker(3, 200), Marker(1, 150), Marker(0, 180) };

        OncologyAnalyzer.MrdResult result = OncologyAnalyzer.DetectMRD(panel);

        Assert.Multiple(() =>
        {
            // 4/530 = 0.007547169811320755 (hand-derived: Sigma alt = 4, Sigma total = 530).
            Assert.That(result.IntegratedMutantAlleleFraction, Is.EqualTo(4.0 / 530.0).Within(1e-12),
                "IMAF = Sigma(alt)/Sigma(total) = 4/530 (INVAR integrated mutant allele fraction).");
            Assert.That(result.IntegratedMutantAlleleFraction, Is.EqualTo(0.007547169811320755).Within(1e-12),
                "Numeric IMAF value of 4/530.");
            Assert.That(result.DetectedVariantCount, Is.EqualTo(2),
                "Loci 1 and 2 have alt reads => detected = 2 => positive.");
        });
    }

    // M7 — panel-level Poisson p = 1 - e^(-n*f*m). n=1000, f=0.001 (IMAF), m=16 => lambda=16.
    [Test]
    public void DetectMRD_PanelDetectionProbability_PoissonM16()
    {
        // 16 markers each with VAF exactly 0.001 (1 alt / 1000 total) => IMAF = 0.001, m = 16.
        var panel = new List<OncologyAnalyzer.TumorMarker>();
        for (int i = 0; i < 16; i++)
        {
            panel.Add(Marker(1, 1000));
        }

        OncologyAnalyzer.MrdResult result = OncologyAnalyzer.DetectMRD(panel, genomeEquivalents: 1000);

        Assert.Multiple(() =>
        {
            Assert.That(result.IntegratedMutantAlleleFraction, Is.EqualTo(0.001).Within(1e-12),
                "IMAF = 16/16000 = 0.001.");
            // 1 - e^(-16) = 0.9999998874648253 (Signatera white paper Fig 2: p = 1 - e^(-nfm)).
            Assert.That(result.DetectionProbability, Is.EqualTo(1.0 - Math.Exp(-16.0)).Within(1e-12),
                "Panel Poisson p = 1 - e^(-n*f*m) with n=1000, f=0.001, m=16 => lambda=16.");
            Assert.That(result.DetectionProbability, Is.EqualTo(0.9999998874648253).Within(1e-12),
                "Numeric value of 1 - e^(-16).");
        });
    }

    // S1 — parameterized threshold: with positivityThreshold=1, a single detected variant is positive.
    [Test]
    public void DetectMRD_ThresholdOne_SingleDetectedIsPositive()
    {
        var panel = new[] { Marker(4, 200), Marker(0, 200), Marker(0, 200) };

        OncologyAnalyzer.MrdResult result = OncologyAnalyzer.DetectMRD(panel, positivityThreshold: 1);

        Assert.That(result.Status, Is.EqualTo(OncologyAnalyzer.MrdStatus.Positive),
            "1 detected >= threshold 1 => positive (parameterized threshold).");
    }

    // S2 — stricter threshold=3: 2 detected is below it => negative.
    [Test]
    public void DetectMRD_ThresholdThree_TwoDetectedIsNegative()
    {
        var panel = new[] { Marker(5, 200), Marker(3, 200), Marker(0, 200) };

        OncologyAnalyzer.MrdResult result = OncologyAnalyzer.DetectMRD(panel, positivityThreshold: 3);

        Assert.Multiple(() =>
        {
            Assert.That(result.DetectedVariantCount, Is.EqualTo(2), "Two markers detected.");
            Assert.That(result.Status, Is.EqualTo(OncologyAnalyzer.MrdStatus.Negative),
                "2 detected < threshold 3 => negative.");
        });
    }

    // S3 — minSupportingReads=3: a locus with only 2 alt reads is NOT counted as detected.
    [Test]
    public void DetectMRD_MinSupportingReadsThree_LowSupportNotDetected()
    {
        var panel = new[] { Marker(5, 200), Marker(2, 200), Marker(3, 200) };

        OncologyAnalyzer.MrdResult result = OncologyAnalyzer.DetectMRD(panel, minSupportingReads: 3);

        Assert.Multiple(() =>
        {
            Assert.That(result.DetectedVariantCount, Is.EqualTo(2),
                "Only the loci with >= 3 alt reads (5 and 3) count; the 2-read locus is excluded.");
            Assert.That(result.Status, Is.EqualTo(OncologyAnalyzer.MrdStatus.Positive),
                "2 detected >= 2 => positive.");
        });
    }

    // C1 — null panel => ArgumentNullException.
    [Test]
    public void DetectMRD_NullPanel_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.DetectMRD(null!),
            "A null marker panel is invalid.");
    }

    // C2 — empty panel => ArgumentException (nothing to interrogate).
    [Test]
    public void DetectMRD_EmptyPanel_Throws()
    {
        Assert.Throws<ArgumentException>(
            () => OncologyAnalyzer.DetectMRD(Array.Empty<OncologyAnalyzer.TumorMarker>()),
            "An empty panel cannot be assessed for MRD.");
    }

    // C3 — positivityThreshold < 1 => ArgumentOutOfRangeException.
    [Test]
    public void DetectMRD_InvalidThreshold_Throws()
    {
        var panel = new[] { Marker(5, 200), Marker(3, 200) };

        Assert.Throws<ArgumentOutOfRangeException>(
            () => OncologyAnalyzer.DetectMRD(panel, positivityThreshold: 0),
            "Positivity threshold must be at least 1.");
    }

    // C5 — minSupportingReads < 1 => ArgumentOutOfRangeException (contract: r_min >= 1).
    [Test]
    public void DetectMRD_InvalidMinSupportingReads_Throws()
    {
        var panel = new[] { Marker(5, 200), Marker(3, 200) };

        Assert.Throws<ArgumentOutOfRangeException>(
            () => OncologyAnalyzer.DetectMRD(panel, minSupportingReads: 0),
            "Minimum supporting reads must be at least 1 (MRD_Detection contract §3.1).");
    }

    // C6 — genomeEquivalents < 0 => ArgumentOutOfRangeException (contract: n >= 0).
    [Test]
    public void DetectMRD_NegativeGenomeEquivalents_Throws()
    {
        var panel = new[] { Marker(5, 200), Marker(3, 200) };

        Assert.Throws<ArgumentOutOfRangeException>(
            () => OncologyAnalyzer.DetectMRD(panel, genomeEquivalents: -1),
            "Genome equivalents n cannot be negative (MRD_Detection contract §3.1).");
    }

    // M7b — documented edge case: with the default genomeEquivalents = 0, lambda = n*f*m = 0 so the
    // panel Poisson detection probability p = 1 - e^(-0) = 0 (MRD_Detection.md §6.1, §3.1 default n=0).
    [Test]
    public void DetectMRD_DefaultGenomeEquivalents_DetectionProbabilityZero()
    {
        var panel = new[] { Marker(3, 200), Marker(2, 200) };

        OncologyAnalyzer.MrdResult result = OncologyAnalyzer.DetectMRD(panel);

        Assert.That(result.DetectionProbability, Is.EqualTo(0.0).Within(1e-12),
            "n = 0 (default) => lambda = 0 => p = 1 - e^0 = 0 (no informative sampling).");
    }

    // M3b — documented edge case: all total reads = 0 => IMAF = 0 and (with n given) p = 0
    // (MRD_Detection.md §6.1: "All total reads = 0 => IMAF = 0, p = 0").
    [Test]
    public void DetectMRD_AllTotalReadsZero_ImafAndProbabilityZero()
    {
        var panel = new[] { Marker(0, 0), Marker(0, 0), Marker(0, 0) };

        OncologyAnalyzer.MrdResult result = OncologyAnalyzer.DetectMRD(panel, genomeEquivalents: 1000);

        Assert.Multiple(() =>
        {
            Assert.That(result.IntegratedMutantAlleleFraction, Is.EqualTo(0.0).Within(1e-12),
                "Sigma(total) = 0 => IMAF defined as 0 (no informative reads).");
            Assert.That(result.DetectionProbability, Is.EqualTo(0.0).Within(1e-12),
                "f = IMAF = 0 => lambda = 0 => p = 0.");
            Assert.That(result.Status, Is.EqualTo(OncologyAnalyzer.MrdStatus.Negative),
                "0 detected < 2 => MRD-negative.");
        });
    }

    // C5 — read counts of a pileup record satisfy 0 <= alt <= total; anything else is an input error, not a zero count.
    [TestCase(-1, 100)]
    [TestCase(0, -1)]
    [TestCase(101, 100)]
    public void InvalidReadCounts_Throw(int altReads, int totalReads)
    {
        OncologyAnalyzer.TumorMarker[] panel = { Marker(3, 200), Marker(altReads, totalReads) };
        OncologyAnalyzer.InvarLocus[] loci = { IL(3, 200, 0.4, 0.001), IL(altReads, totalReads, 0.4, 0.001) };

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.DetectMRD(panel));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.TrackVariantsOverTime(new[] { panel }));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.IsVariantDetected(panel[1]));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.IntegratedMutantAlleleFractionV2(loci));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.EstimateInvarSignal(loci));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.SuppressOutlierLoci(loci));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.IsInvarContaminationRisk(loci));
        });
    }

    // C6 — the same for records with strand counts: each strand >= 0 and their sum <= DP.
    [TestCase(-1, 2, 100)]
    [TestCase(2, -1, 100)]
    [TestCase(60, 41, 100)]
    [TestCase(int.MaxValue, 1, int.MaxValue)]
    public void InvalidStrandReadCounts_Throw(int altForward, int altReverse, int depth)
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.EstimateLocusBackground(
                new[] { new OncologyAnalyzer.ControlLocusObservation("A", altForward, altReverse, depth) }));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.EstimateContextBackgrounds(
                new[] { Off('C', 'T', "ACG", altForward, altReverse, depth) }));
        });
    }

    #endregion

    #region IsVariantDetected

    // Direct coverage of the per-locus presence call (MRD_Detection.md §2.2: detected iff a_i >= r_min).
    // Boundary at the default cutoff r_min = 1: exactly 1 alt read counts as detected, 0 does not.
    [Test]
    public void IsVariantDetected_DefaultCutoff_OneAltReadIsDetected()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.IsVariantDetected(Marker(1, 200)), Is.True,
                "1 alt read >= default r_min = 1 => detected.");
            Assert.That(OncologyAnalyzer.IsVariantDetected(Marker(0, 200)), Is.False,
                "0 alt reads < r_min = 1 => not detected.");
        });
    }

    // Boundary at a custom cutoff r_min = 3: exactly 3 detected, 2 not detected (Wan 2020 background rule).
    [Test]
    public void IsVariantDetected_CustomCutoff_BoundaryExactlyAtThreshold()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.IsVariantDetected(Marker(3, 200), minSupportingReads: 3), Is.True,
                "alt = 3 >= r_min = 3 => detected (boundary inclusive).");
            Assert.That(OncologyAnalyzer.IsVariantDetected(Marker(2, 200), minSupportingReads: 3), Is.False,
                "alt = 2 < r_min = 3 => not detected.");
        });
    }

    // minSupportingReads < 1 is invalid for the per-locus call as well.
    [Test]
    public void IsVariantDetected_InvalidMinSupportingReads_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(
            () => OncologyAnalyzer.IsVariantDetected(Marker(1, 200), minSupportingReads: 0),
            "Minimum supporting reads must be at least 1.");
    }

    #endregion

    #region TrackVariantsOverTime

    // M8 — longitudinal: detected counts [0,1,2,3] => status [neg,neg,pos,pos]; first positive at index 2.
    [Test]
    public void TrackVariantsOverTime_RisingSignal_FirstPositiveAtIndexTwo()
    {
        var t0 = new[] { Marker(0, 200), Marker(0, 200), Marker(0, 200) }; // 0 detected
        var t1 = new[] { Marker(4, 200), Marker(0, 200), Marker(0, 200) }; // 1 detected
        var t2 = new[] { Marker(4, 200), Marker(3, 200), Marker(0, 200) }; // 2 detected
        var t3 = new[] { Marker(4, 200), Marker(3, 200), Marker(2, 200) }; // 3 detected
        var timeline = new[] { t0, t1, t2, t3 };

        OncologyAnalyzer.MrdLongitudinalResult result = OncologyAnalyzer.TrackVariantsOverTime(timeline);

        Assert.Multiple(() =>
        {
            Assert.That(result.Timepoints.Count, Is.EqualTo(4), "Four timepoints in order.");
            Assert.That(result.Timepoints[0].Result.Status, Is.EqualTo(OncologyAnalyzer.MrdStatus.Negative),
                "t0: 0 detected => negative.");
            Assert.That(result.Timepoints[1].Result.Status, Is.EqualTo(OncologyAnalyzer.MrdStatus.Negative),
                "t1: 1 detected < 2 => negative.");
            Assert.That(result.Timepoints[2].Result.Status, Is.EqualTo(OncologyAnalyzer.MrdStatus.Positive),
                "t2: 2 detected => positive.");
            Assert.That(result.Timepoints[3].Result.Status, Is.EqualTo(OncologyAnalyzer.MrdStatus.Positive),
                "t3: 3 detected => positive.");
            Assert.That(result.FirstPositiveIndex, Is.EqualTo(2),
                "Earliest MRD-positive timepoint is index 2.");
        });
    }

    // S4 — all-negative timeline => FirstPositiveIndex = -1.
    [Test]
    public void TrackVariantsOverTime_AllNegative_FirstPositiveMinusOne()
    {
        var t0 = new[] { Marker(0, 200), Marker(0, 200) };
        var t1 = new[] { Marker(3, 200), Marker(0, 200) }; // only 1 detected => negative
        var timeline = new[] { t0, t1 };

        OncologyAnalyzer.MrdLongitudinalResult result = OncologyAnalyzer.TrackVariantsOverTime(timeline);

        Assert.Multiple(() =>
        {
            Assert.That(result.FirstPositiveIndex, Is.EqualTo(-1),
                "No timepoint reaches >= 2 detected => no positive => -1.");
            Assert.That(result.Timepoints[1].TimepointIndex, Is.EqualTo(1),
                "Timepoint indices preserve input order.");
        });
    }

    // C4 — null timepoints => ArgumentNullException.
    [Test]
    public void TrackVariantsOverTime_NullTimepoints_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.TrackVariantsOverTime(null!),
            "A null timepoint series is invalid.");
    }

    #endregion

    #region IntegratedMutantAlleleFractionV2 (INVAR background-subtracted, depth-weighted)

    // Helper: an INVAR locus (alt, total, tumourAF, background).
    private static OncologyAnalyzer.InvarLocus IL(int alt, int total, double af, double bg) =>
        new(alt, total, af, bg);

    // M9 — INVAR2 calculateIMAFv2: per-locus bs = max(0, VAF - background), then depth-weighted mean.
    // Two loci, both above background; hand-derived:
    //  locus1 VAF = 50/1000 = 0.05, bg = 0.01 => bs = 0.04; depth 1000
    //  locus2 VAF = 20/1000 = 0.02, bg = 0.01 => bs = 0.01; depth 1000
    //  IMAFv2 = (0.04*1000 + 0.01*1000) / 2000 = 50/2000 = 0.025
    [Test]
    public void IntegratedMutantAlleleFractionV2_TwoLociAboveBackground_DepthWeightedSubtractedMean()
    {
        var loci = new[] { IL(50, 1000, 0.5, 0.01), IL(20, 1000, 0.5, 0.01) };

        double imafV2 = OncologyAnalyzer.IntegratedMutantAlleleFractionV2(loci);

        Assert.That(imafV2, Is.EqualTo(0.025).Within(1e-12),
            "IMAFv2 = weighted.mean(max(0, VAF - bg), depth) = (0.04*1000 + 0.01*1000)/2000 = 0.025 (INVAR2).");
    }

    // M10 — a locus whose VAF is at/below background contributes 0 (pmax(0, .) clamps the subtraction).
    //  locus1 VAF = 0.05, bg = 0.01 => bs = 0.04 (depth 1000)
    //  locus2 VAF = 0.005, bg = 0.01 => bs = max(0, -0.005) = 0 (depth 1000)
    //  IMAFv2 = (0.04*1000 + 0*1000)/2000 = 40/2000 = 0.02
    [Test]
    public void IntegratedMutantAlleleFractionV2_LocusBelowBackground_ContributesZero()
    {
        var loci = new[] { IL(50, 1000, 0.5, 0.01), IL(5, 1000, 0.5, 0.01) };

        double imafV2 = OncologyAnalyzer.IntegratedMutantAlleleFractionV2(loci);

        Assert.That(imafV2, Is.EqualTo(0.02).Within(1e-12),
            "Below-background locus subtracts to 0 (pmax) => IMAFv2 = 0.04*1000/2000 = 0.02 (INVAR2).");
    }

    // M11 — pure background everywhere => every bs = 0 => IMAFv2 = 0 (background subtraction removes noise).
    [Test]
    public void IntegratedMutantAlleleFractionV2_PureBackground_Zero()
    {
        // Each locus has VAF exactly equal to background (1/1000 = 0.001 == bg).
        var loci = new[] { IL(1, 1000, 0.5, 0.001), IL(1, 1000, 0.5, 0.001), IL(1, 1000, 0.5, 0.001) };

        double imafV2 = OncologyAnalyzer.IntegratedMutantAlleleFractionV2(loci);

        Assert.That(imafV2, Is.EqualTo(0.0).Within(1e-12),
            "VAF == background at every locus => max(0, VAF-bg) = 0 => IMAFv2 = 0.");
    }

    // M11b — INVAR2 calculateIMAFv2 pools the loci of a context BEFORE subtracting its background.
    //  A[C>T]G: (0 + 6)/(1000 + 2000) - 0.001 = 0.001; A[T>G]A: 3/500 - 0.002 = 0.004 => (0.001*3000 + 0.004*500)/3500.
    //  Subtracting per locus would give (0.002*2000 + 0.004*500)/3500 = 0.0017143. With the second locus an outlier: 0.0013333.
    [Test]
    public void IntegratedMutantAlleleFractionV2_LociOfOneContext_ArePooledBeforeSubtraction()
    {
        OncologyAnalyzer.InvarLocus[] loci =
        {
            IL(0, 1000, 0.5, 0.001) with { MutationContext = "A[C>T]G" },
            IL(6, 2000, 0.5, 0.001) with { MutationContext = "A[C>T]G" },
            IL(3, 500, 0.5, 0.002) with { MutationContext = "A[T>G]A" },
        };

        Assert.That(OncologyAnalyzer.IntegratedMutantAlleleFractionV2(loci), Is.EqualTo(0.0014285714285714286).Within(1e-15));

        loci[1] = loci[1] with { OutlierPass = false };
        Assert.That(OncologyAnalyzer.IntegratedMutantAlleleFractionV2(loci), Is.EqualTo(0.0013333333333333333).Within(1e-15));
    }

    // C7 — zero-coverage loci contribute no weight; all-zero-coverage => IMAFv2 = 0.
    [Test]
    public void IntegratedMutantAlleleFractionV2_NoCoverage_Zero()
    {
        var loci = new[] { IL(0, 0, 0.5, 0.01) };

        double imafV2 = OncologyAnalyzer.IntegratedMutantAlleleFractionV2(loci);

        Assert.That(imafV2, Is.EqualTo(0.0).Within(1e-12),
            "Total depth 0 => no weight => IMAFv2 = 0.");
    }

    // C8 — null loci => ArgumentNullException.
    [Test]
    public void IntegratedMutantAlleleFractionV2_Null_Throws()
    {
        Assert.Throws<ArgumentNullException>(
            () => OncologyAnalyzer.IntegratedMutantAlleleFractionV2(null!),
            "Null loci collection is invalid.");
    }

    #endregion

    #region EstimateInvarSignal (INVAR GLRT: background subtraction + AF weighting)

    // Builds n identical loci with the given per-locus mutant-read count, depth, tumour AF and background.
    private static OncologyAnalyzer.InvarLocus[] UniformLoci(int n, int alt, int total, double af, double bg)
    {
        var loci = new OncologyAnalyzer.InvarLocus[n];
        for (int i = 0; i < n; i++)
        {
            loci[i] = IL(alt, total, af, bg);
        }

        return loci;
    }

    // M12 — Background subtraction removes pure noise: mutant reads only at the background rate
    // (M = 1 per 1000 reads, e = 0.001) => EM p-hat ~ 0 and LR ~ 0 => NOT detected.
    // Reference (original INVAR2 R code, one row per read): p-hat = 3.2757e-5, LR = -8.4847e-8 (EM not converged).
    [Test]
    public void EstimateInvarSignal_PureBackground_NotDetectedAndZeroFraction()
    {
        var loci = UniformLoci(n: 50, alt: 1, total: 1000, af: 0.4, bg: 0.001);

        OncologyAnalyzer.InvarSignalResult result = OncologyAnalyzer.EstimateInvarSignal(loci);

        Assert.Multiple(() =>
        {
            Assert.That(result.EstimatedTumorFraction, Is.EqualTo(3.2757161125010135e-05).Within(1e-15),
                "Pure-background reads => EM ctDNA fraction p-hat ~ 0 (INVAR2 estimate_p_EM).");
            Assert.That(result.LikelihoodRatio, Is.EqualTo(-8.4846956774700666e-08).Within(1e-13),
                "Pure background => GLRT LR ~ 0 (no ctDNA evidence above background).");
            Assert.That(result.Detected, Is.False,
                "LR ~ 0 (and barely any signal) => not detected with default threshold 0 only via near-zero LR.");
        });
    }

    // M13 — Injected signal is recovered: tumour AF 0.4, background 0.001, depth 1000, injected p = 0.01
    // => expected mutant rate q = 0.01*g + 0.001*0.99 with g = 0.4*0.999+0.6*0.001 => M = round(q*1000) = 5.
    // Reference (original INVAR2 R code, calculateLikelihoodRatioForSampleWithoutSize: DP = 1, one row per read):
    // p-hat = 0.01002004, LR = 0.004055208 per read.
    [Test]
    public void EstimateInvarSignal_InjectedOnePercent_RecoversFractionAndDetects()
    {
        var loci = UniformLoci(n: 50, alt: 5, total: 1000, af: 0.4, bg: 0.001);

        OncologyAnalyzer.InvarSignalResult result = OncologyAnalyzer.EstimateInvarSignal(loci);

        Assert.Multiple(() =>
        {
            Assert.That(result.EstimatedTumorFraction, Is.EqualTo(0.010020040080160301).Within(1e-12),
                "EM recovers the injected ctDNA fraction ~ 0.010 (INVAR2 estimate_p_EM reference).");
            Assert.That(result.LikelihoodRatio, Is.EqualTo(0.004055208279659564).Within(1e-13),
                "Per-read GLRT statistic for injected p = 0.01 (INVAR2 calc_likelihood_ratio reference).");
            Assert.That(result.Detected, Is.True,
                "LR > 0 with mutant reads present => detected at default threshold.");
            Assert.That(result.LocusCount, Is.EqualTo(50), "All 50 loci are informative (AF > 0).");
        });
    }

    // M14 — Recovery at higher injection: injected p = 0.05 (M = 21) => p-hat = 0.0501002, LR = 0.0441365 per read.
    [Test]
    public void EstimateInvarSignal_InjectedFivePercent_RecoversFraction()
    {
        var loci = UniformLoci(n: 50, alt: 21, total: 1000, af: 0.4, bg: 0.001);

        OncologyAnalyzer.InvarSignalResult result = OncologyAnalyzer.EstimateInvarSignal(loci);

        Assert.Multiple(() =>
        {
            Assert.That(result.EstimatedTumorFraction, Is.EqualTo(0.05010020040080157).Within(1e-12),
                "EM recovers injected ctDNA fraction ~ 0.050 (INVAR2 reference).");
            Assert.That(result.LikelihoodRatio, Is.EqualTo(0.044136520932627557).Within(1e-13),
                "Per-read GLRT statistic for injected p = 0.05 (INVAR2 reference).");
            Assert.That(result.Detected, Is.True, "Strong signal => detected.");
        });
    }

    // M15 — Monotonicity: more injected signal => strictly larger GLRT statistic (INVAR2 reference table).
    // M/locus for inj {0, 0.005, 0.01, 0.02, 0.05} at AF 0.4, e 0.001, depth 1000 => {1, 5, 5, 9, 21}.
    [Test]
    public void EstimateInvarSignal_RisingSignal_LikelihoodRatioMonotoneIncreasing()
    {
        int[] mutantReads = { 1, 5, 5, 9, 21 };
        var lrs = new double[mutantReads.Length];
        for (int i = 0; i < mutantReads.Length; i++)
        {
            var loci = UniformLoci(n: 50, alt: mutantReads[i], total: 1000, af: 0.4, bg: 0.001);
            lrs[i] = OncologyAnalyzer.EstimateInvarSignal(loci).LikelihoodRatio;
        }

        Assert.Multiple(() =>
        {
            for (int i = 1; i < lrs.Length; i++)
            {
                Assert.That(lrs[i], Is.GreaterThanOrEqualTo(lrs[i - 1] - 1e-9),
                    $"LR must be non-decreasing as injected signal rises (step {i}): {lrs[i - 1]} -> {lrs[i]}.");
            }

            // Pinned reference endpoints: pure background ~ 0, strongest 0.0441 per read (INVAR2).
            Assert.That(lrs[0], Is.EqualTo(0.0).Within(1e-6), "Pure background LR ~ 0.");
            Assert.That(lrs[^1], Is.EqualTo(0.044136520932627557).Within(1e-13), "Strongest signal LR (INVAR2).");
        });
    }

    // M16 — AF weighting boosts sensitivity vs flat pooling on a low-signal mixture.
    // 20 high-AF loci (0.5) + 20 low-AF loci (0.05), depth 2000, e 0.002, injected p = 0.008.
    // Mutant reads per locus from its TRUE AF: high-AF M = round(q_high*2000), low-AF M = round(q_low*2000).
    // Weighted model uses true per-locus AF; "unweighted" replaces every AF by the panel mean AF (0.275).
    // Reference (Evidence AF-weighting dataset): weighted LR 0.0013278 > unweighted LR 0.0009561 per read (original INVAR2 R code).
    [Test]
    public void EstimateInvarSignal_AfWeighting_HigherLikelihoodRatioThanFlatPooling()
    {
        const int depth = 2000;
        const double e = 0.002;
        const double injected = 0.008;
        const double highAf = 0.5;
        const double lowAf = 0.05;

        double G(double af) => (af * (1 - e)) + ((1 - af) * e);
        int MutantReads(double af)
        {
            double q = (injected * G(af)) + (e * (1 - injected));
            return (int)Math.Round(q * depth);
        }

        int mHigh = MutantReads(highAf);
        int mLow = MutantReads(lowAf);
        double meanAf = ((20 * highAf) + (20 * lowAf)) / 40.0; // 0.275

        var weighted = new List<OncologyAnalyzer.InvarLocus>();
        var flat = new List<OncologyAnalyzer.InvarLocus>();
        for (int i = 0; i < 20; i++)
        {
            weighted.Add(IL(mHigh, depth, highAf, e));
            flat.Add(IL(mHigh, depth, meanAf, e));
        }

        for (int i = 0; i < 20; i++)
        {
            weighted.Add(IL(mLow, depth, lowAf, e));
            flat.Add(IL(mLow, depth, meanAf, e));
        }

        double weightedLr = OncologyAnalyzer.EstimateInvarSignal(weighted).LikelihoodRatio;
        double flatLr = OncologyAnalyzer.EstimateInvarSignal(flat).LikelihoodRatio;

        Assert.Multiple(() =>
        {
            Assert.That(weightedLr, Is.GreaterThan(flatLr),
                "Per-locus AF weighting concentrates signal at high-SNR loci => larger GLRT than flat pooling.");
            Assert.That(weightedLr, Is.EqualTo(0.001327837742361615).Within(1e-13),
                "Weighted GLRT (INVAR2 AF-weighting reference).");
            Assert.That(flatLr, Is.EqualTo(0.00095606839095053672).Within(1e-13),
                "Flat-pooled GLRT (INVAR2 AF-weighting reference).");
        });
    }

    // S5 — detectionThreshold gates the call: a weak signal whose LR is below the threshold is NOT detected.
    [Test]
    public void EstimateInvarSignal_HighDetectionThreshold_WeakSignalNotDetected()
    {
        // LR = 0.004055 per read (INVAR2). A threshold of 0.005 is not reached.
        var loci = UniformLoci(n: 50, alt: 5, total: 1000, af: 0.4, bg: 0.001);

        OncologyAnalyzer.InvarSignalResult low = OncologyAnalyzer.EstimateInvarSignal(loci, detectionThreshold: 0.0);
        OncologyAnalyzer.InvarSignalResult high = OncologyAnalyzer.EstimateInvarSignal(loci, detectionThreshold: 0.005);

        Assert.Multiple(() =>
        {
            Assert.That(low.Detected, Is.True, "At threshold 0 the positive LR is detected.");
            Assert.That(high.Detected, Is.False,
                "LR 0.004055 < threshold 0.005 => not detected (specificity knob).");
        });
    }

    // S6 — zero background is replaced by 1/BACKGROUND_DP so the likelihood stays finite (INVAR2 doMain guard);
    // a clear signal with e = 0 is still recovered and detected.
    [Test]
    public void EstimateInvarSignal_ZeroBackground_FiniteAndDetects()
    {
        var loci = UniformLoci(n: 50, alt: 10, total: 1000, af: 0.4, bg: 0.0);

        OncologyAnalyzer.InvarSignalResult result = OncologyAnalyzer.EstimateInvarSignal(loci);

        Assert.Multiple(() =>
        {
            Assert.That(double.IsFinite(result.LikelihoodRatio), Is.True,
                "Zero background is replaced by one error in the sample depth => log-likelihood finite.");
            Assert.That(result.EstimatedTumorFraction, Is.GreaterThan(0.0),
                "Clear mutant signal => positive ctDNA fraction estimate.");
            Assert.That(result.Detected, Is.True, "Clear signal => detected.");
        });
    }

    // S6b — zero background with a known control depth: e = 1/BACKGROUND_DP, not 1/plasma depth (INVAR2 doMain).
    [TestCase(50_000L, 0.052216048687258175, 0.02495099803992161)]
    [TestCase(2_000_000L, 0.08908553803051851, 0.024998774998774995)]
    public void EstimateInvarSignal_ZeroBackgroundWithDepth_MatchesInvar2(long backgroundDepth, double expectedLr, double expectedP)
    {
        IEnumerable<OncologyAnalyzer.InvarLocus> loci = UniformLoci(n: 50, alt: 10, total: 1000, af: 0.4, bg: 0.0)
            .Select(l => l with { BackgroundDepth = backgroundDepth });

        OncologyAnalyzer.InvarSignalResult result = OncologyAnalyzer.EstimateInvarSignal(loci);

        Assert.Multiple(() =>
        {
            Assert.That(result.LikelihoodRatio, Is.EqualTo(expectedLr).Within(1e-13));
            Assert.That(result.EstimatedTumorFraction, Is.EqualTo(expectedP).Within(1e-12));
        });
    }

    // S6c — loci of different depth: every read weighs the same (INVAR2 rows are reads, not loci).
    [Test]
    public void EstimateInvarSignal_MixedDepths_MatchesInvar2PerReadStatistic()
    {
        var loci = new[] { IL(3, 150, 0.6, 0.0004), IL(0, 900, 0.2, 0.002), IL(12, 2500, 0.35, 0.001) };

        OncologyAnalyzer.InvarSignalResult result = OncologyAnalyzer.EstimateInvarSignal(loci);

        Assert.Multiple(() =>
        {
            Assert.That(result.LikelihoodRatio, Is.EqualTo(0.0042186759956137354).Within(1e-13));
            Assert.That(result.EstimatedTumorFraction, Is.EqualTo(0.010776223398148481).Within(1e-12));
        });
    }

    // S6d — loci that fail a filter do not enter the likelihood; a statistic of 0 is not a detection (INVAR2 threshold 1e-31).
    [Test]
    public void EstimateInvarSignal_FilteredLoci_AreIgnored()
    {
        OncologyAnalyzer.InvarLocus good = IL(5, 1000, 0.4, 0.001);
        OncologyAnalyzer.InvarLocus bad = IL(500, 1000, 0.4, 0.001);
        double expected = OncologyAnalyzer.EstimateInvarSignal(new[] { good }).LikelihoodRatio;

        foreach (OncologyAnalyzer.InvarLocus failed in new[]
                 { bad with { OutlierPass = false }, bad with { LocusNoisePass = false }, bad with { BothStrandsPass = false } })
        {
            OncologyAnalyzer.InvarSignalResult result = OncologyAnalyzer.EstimateInvarSignal(new[] { good, failed });
            Assert.That(result.LikelihoodRatio, Is.EqualTo(expected).Within(1e-15));
            Assert.That(result.IntegratedMutantAlleleFractionV2, Is.EqualTo(0.004).Within(1e-15));
        }
    }

    [Test]
    public void EstimateInvarSignal_ZeroStatistic_NotDetected()
    {
        // e = 0.5 => g = e: tumour and background reads cannot be told apart, the likelihood does not depend on p.
        OncologyAnalyzer.InvarSignalResult result = OncologyAnalyzer.EstimateInvarSignal(new[] { IL(1, 2, 0.4, 0.5) });

        Assert.Multiple(() =>
        {
            Assert.That(result.LikelihoodRatio, Is.EqualTo(0.0).Within(1e-15));
            Assert.That(result.Detected, Is.False);
        });
    }

    [Test]
    public void EstimateInvarSignal_InvalidLocusOrThreshold_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.EstimateInvarSignal(new[] { IL(1, 10, double.NaN, 0.1) }));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.EstimateInvarSignal(new[] { IL(1, 10, 0.4, double.NaN) }));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.EstimateInvarSignal(new[] { IL(1, 10, 0.4, 0.1) }, double.NaN));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.EstimateInvarSignal(new[] { IL(1, 10, 0.4, 0.0) with { BackgroundDepth = -1 } }));
            Assert.Throws<ArgumentException>(
                () => OncologyAnalyzer.EstimateInvarSignal(new[] { IL(1, 1, 0.4, 0.0) }), "1/depth = 1 is not an error rate.");
        });
    }

    // C9 — null loci => ArgumentNullException.
    [Test]
    public void EstimateInvarSignal_NullLoci_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.EstimateInvarSignal(null!),
            "Null loci collection is invalid.");
    }

    // C10 — no informative locus (every tumour AF = 0) => ArgumentException.
    [Test]
    public void EstimateInvarSignal_NoInformativeLocus_Throws()
    {
        var loci = new[] { IL(5, 1000, 0.0, 0.001), IL(3, 1000, 0.0, 0.001) };

        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.EstimateInvarSignal(loci),
            "All tumour AF = 0 => no informative locus to estimate signal.");
    }

    // C11 — negative detection threshold => ArgumentOutOfRangeException.
    [Test]
    public void EstimateInvarSignal_NegativeThreshold_Throws()
    {
        var loci = UniformLoci(n: 5, alt: 5, total: 1000, af: 0.4, bg: 0.001);

        Assert.Throws<ArgumentOutOfRangeException>(
            () => OncologyAnalyzer.EstimateInvarSignal(loci, detectionThreshold: -1.0),
            "Detection threshold cannot be negative.");
    }

    // C12 — out-of-range tumour AF (> 1) => ArgumentOutOfRangeException.
    [Test]
    public void EstimateInvarSignal_TumourAfAboveOne_Throws()
    {
        var loci = new[] { IL(5, 1000, 1.5, 0.001) };

        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.EstimateInvarSignal(loci),
            "Tumour allele fraction must be in [0, 1].");
    }

    // C13 — out-of-range background rate (>= 1) => ArgumentOutOfRangeException.
    [Test]
    public void EstimateInvarSignal_BackgroundRateAtOne_Throws()
    {
        var loci = new[] { IL(5, 1000, 0.4, 1.0) };

        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.EstimateInvarSignal(loci),
            "Background error rate must be in [0, 1).");
    }

    #endregion

    #region EstimateInvarSignalWithSize (INVAR fragment-size-weighted GLRT)

    // Builds the canonical short-tumour-fragment molecule set used by the size-weighting reference
    // (Evidence "SIZE scenario", INVAR2 calc_likelihood_ratio_with_RL). Two size bins: SHORT (len 120,
    // tumour-enriched) and LONG (len 170, normal-enriched). 200 molecules; 12 mutant (10 short, 2 long),
    // 188 wild-type (38 short, 150 long). Tumour AF 0.4, background 0.002.
    private const int ShortLen = 120;
    private const int LongLen = 170;
    private const double SizeAf = 0.4;
    private const double SizeBg = 0.002;

    private static List<OncologyAnalyzer.InvarMolecule> ShortTumourMolecules()
    {
        var mols = new List<OncologyAnalyzer.InvarMolecule>();
        void Add(bool mut, int len, int n)
        {
            for (int i = 0; i < n; i++)
            {
                mols.Add(new OncologyAnalyzer.InvarMolecule(mut, len, SizeAf, SizeBg));
            }
        }

        Add(mut: true, ShortLen, 10);
        Add(mut: true, LongLen, 2);
        Add(mut: false, ShortLen, 38);
        Add(mut: false, LongLen, 150);
        return mols;
    }

    // Size profile (empirical proportions): tumour short-enriched (0.8 short / 0.2 long),
    // normal long-enriched (0.2 short / 0.8 long). INVAR2 sizeCharacterisation PROPORTION = COUNT/TOTAL.
    private static OncologyAnalyzer.FragmentSizeProfile ShortTumourProfile()
    {
        var mutantCounts = new Dictionary<int, int> { [ShortLen] = 80, [LongLen] = 20 };
        var normalCounts = new Dictionary<int, int> { [ShortLen] = 20, [LongLen] = 80 };
        return new OncologyAnalyzer.FragmentSizeProfile(mutantCounts, normalCounts);
    }

    // SW1 — size-weighting increases the detection statistic vs the no-size GLRT when tumour fragments are
    // shorter than background. Reference (Python port of INVAR2 with-RL formulas, Evidence SIZE scenario):
    //  size-weighted LR = 0.19691792427890276, p-hat = 0.12042621132507245.
    [Test]
    public void EstimateInvarSignalWithSize_ShortTumourFragments_HigherLikelihoodRatioThanNoSize()
    {
        List<OncologyAnalyzer.InvarMolecule> mols = ShortTumourMolecules();
        OncologyAnalyzer.FragmentSizeProfile profile = ShortTumourProfile();

        OncologyAnalyzer.InvarSignalResult sized =
            OncologyAnalyzer.EstimateInvarSignalWithSize(mols, profile);

        // No-size GLRT on the same molecules: one InvarLocus per molecule (depth 1, alt = mutant indicator).
        var noSizeLoci = new List<OncologyAnalyzer.InvarLocus>();
        foreach (OncologyAnalyzer.InvarMolecule m in mols)
        {
            noSizeLoci.Add(IL(m.IsMutant ? 1 : 0, 1, m.TumorAlleleFraction, m.BackgroundErrorRate));
        }

        OncologyAnalyzer.InvarSignalResult noSize = OncologyAnalyzer.EstimateInvarSignal(noSizeLoci);

        Assert.Multiple(() =>
        {
            // Pinned reference values from the INVAR2 with-RL formulas (computed independently in Python).
            Assert.That(sized.LikelihoodRatio, Is.EqualTo(0.19691792427890276).Within(1e-9),
                "Size-weighted GLRT LR matches the INVAR2 calc_likelihood_ratio_with_RL reference.");
            Assert.That(sized.EstimatedTumorFraction, Is.EqualTo(0.12042621132507245).Within(1e-9),
                "Size-weighted EM p-hat matches the INVAR2 estimate_p_EM_with_RL reference.");
            Assert.That(sized.LikelihoodRatio, Is.GreaterThan(noSize.LikelihoodRatio),
                "Short tumour fragments => size-weighting raises the GLRT above the no-size statistic.");
            Assert.That(sized.Detected, Is.True, "Positive size-weighted LR with mutant molecules => detected.");
        });
    }

    // SW2 — uniform size profile (mutant and normal identical) reduces to the no-size GLRT magnitude:
    // when P1 == P0 the size factor cancels and the with-RL statistic carries no extra discrimination.
    [Test]
    public void EstimateInvarSignalWithSize_FlatProfile_NoSizeAdvantage()
    {
        var mutantCounts = new Dictionary<int, int> { [ShortLen] = 50, [LongLen] = 50 };
        var normalCounts = new Dictionary<int, int> { [ShortLen] = 50, [LongLen] = 50 };
        var flat = new OncologyAnalyzer.FragmentSizeProfile(mutantCounts, normalCounts);

        List<OncologyAnalyzer.InvarMolecule> mols = ShortTumourMolecules();
        OncologyAnalyzer.InvarSignalResult sized = OncologyAnalyzer.EstimateInvarSignalWithSize(mols, flat);

        var noSizeLoci = new List<OncologyAnalyzer.InvarLocus>();
        foreach (OncologyAnalyzer.InvarMolecule m in mols)
        {
            noSizeLoci.Add(IL(m.IsMutant ? 1 : 0, 1, m.TumorAlleleFraction, m.BackgroundErrorRate));
        }

        OncologyAnalyzer.InvarSignalResult noSize = OncologyAnalyzer.EstimateInvarSignal(noSizeLoci);

        Assert.That(sized.LikelihoodRatio, Is.EqualTo(noSize.LikelihoodRatio).Within(1e-9),
            "A flat (P1 == P0) size profile makes the with-RL GLRT equal to the no-size GLRT.");
    }

    // SW2b — onlyWeighMutants: wild-type molecules get 1/241 in both profiles (INVAR2 --only-weigh-mutants).
    [Test]
    public void EstimateInvarSignalWithSize_OnlyWeighMutants_MatchesInvar2()
    {
        OncologyAnalyzer.InvarSignalResult result = OncologyAnalyzer.EstimateInvarSignalWithSize(
            ShortTumourMolecules(), ShortTumourProfile(), onlyWeighMutants: true);

        Assert.Multiple(() =>
        {
            Assert.That(result.LikelihoodRatio, Is.EqualTo(0.20298389038915587).Within(1e-12));
            Assert.That(result.EstimatedTumorFraction, Is.EqualTo(0.14641999668812558).Within(1e-12));
        });
    }

    // SW2c — EM estimate worse than p = 0 (not converged after 200 iterations): INVAR2 falls back to a grid search.
    //  e 0.0011, AF 0.02: EM alone p = 0.004677, LR = -1.19e-5; grid search p = 0, LR = 0.
    //  e 0.00098, AF 0.002: the EM estimate is already better than p = 0 and is kept.
    [TestCase(0.0011, 0.02, 0.0, 0.0)]
    [TestCase(0.001, 0.4, 0.0, 0.0)]
    [TestCase(0.00098, 0.002, 2.0290675983858364e-07, 0.01000015448231337)]
    public void EstimateInvarSignalWithSize_EmNotConverged_UsesGridSearch(
        double background, double tumourAf, double expectedLr, double expectedP)
    {
        List<OncologyAnalyzer.InvarMolecule> molecules = Enumerable.Range(0, 1000)
            .Select(i => new OncologyAnalyzer.InvarMolecule(i == 0, ShortLen, tumourAf, background))
            .ToList();
        var flat = new Dictionary<int, int> { [ShortLen] = 1 };

        OncologyAnalyzer.InvarSignalResult result = OncologyAnalyzer.EstimateInvarSignalWithSize(
            molecules, new OncologyAnalyzer.FragmentSizeProfile(flat, flat));

        Assert.Multiple(() =>
        {
            Assert.That(result.LikelihoodRatio, Is.EqualTo(expectedLr).Within(1e-13).And.GreaterThanOrEqualTo(0.0));
            Assert.That(result.EstimatedTumorFraction, Is.EqualTo(expectedP).Within(1e-9));
        });
    }

    // SW2d — zero background: 1/BACKGROUND_DP, whatever the order of the molecules (the first molecule used to get e = 1).
    [Test]
    public void EstimateInvarSignalWithSize_ZeroBackground_UsesBackgroundDepthAndIgnoresOrder()
    {
        List<OncologyAnalyzer.InvarMolecule> Molecules(double background, long depth) => ShortTumourMolecules()
            .ConvertAll(m => m with { BackgroundErrorRate = background, BackgroundDepth = depth });
        List<OncologyAnalyzer.InvarMolecule> reversed = Molecules(0.0, 0);
        reversed.Reverse();

        double Lr(IEnumerable<OncologyAnalyzer.InvarMolecule> molecules) =>
            OncologyAnalyzer.EstimateInvarSignalWithSize(molecules, ShortTumourProfile()).LikelihoodRatio;

        Assert.Multiple(() =>
        {
            Assert.That(Lr(Molecules(0.0, 500)), Is.EqualTo(0.19691792427890675).Within(1e-12), "1/500 = 0.002, the SW1 rate.");
            Assert.That(Lr(Molecules(0.0, 0)), Is.EqualTo(Lr(Molecules(1.0 / 200, 0))).Within(1e-12), "Unknown depth: 200 molecules.");
            Assert.That(Lr(reversed), Is.EqualTo(Lr(Molecules(0.0, 0))).Within(1e-12));
        });
    }

    // SW2e — INVAR2 stops when a molecule has no length probability.
    [TestCase(59)]
    [TestCase(301)]
    public void EstimateInvarSignalWithSize_LengthOutsideWindow_Throws(int length)
    {
        var molecules = new[] { new OncologyAnalyzer.InvarMolecule(true, length, SizeAf, SizeBg) };

        Assert.Throws<ArgumentException>(
            () => OncologyAnalyzer.EstimateInvarSignalWithSize(molecules, ShortTumourProfile()));
    }

    [Test]
    public void EstimateInvarSignalWithSize_ZeroProbabilityInBothProfiles_Throws()
    {
        var single = new Dictionary<int, int> { [ShortLen] = 1 };
        OncologyAnalyzer.FragmentSizeProfile zero = OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(single, single);

        Assert.Throws<ArgumentException>(
            () => OncologyAnalyzer.EstimateInvarSignalWithSize(ShortTumourMolecules(), zero));
    }

    // SW3 — null molecules => ArgumentNullException.
    [Test]
    public void EstimateInvarSignalWithSize_NullMolecules_Throws()
    {
        Assert.Throws<ArgumentNullException>(
            () => OncologyAnalyzer.EstimateInvarSignalWithSize(null!, ShortTumourProfile()),
            "Null molecule set is invalid.");
    }

    // SW4 — null size profile => ArgumentNullException.
    [Test]
    public void EstimateInvarSignalWithSize_NullProfile_Throws()
    {
        Assert.Throws<ArgumentNullException>(
            () => OncologyAnalyzer.EstimateInvarSignalWithSize(ShortTumourMolecules(), null!),
            "Null size profile is invalid.");
    }

    // SW5 — no informative molecule (all tumour AF = 0) => ArgumentException.
    [Test]
    public void EstimateInvarSignalWithSize_NoInformativeMolecule_Throws()
    {
        var mols = new[] { new OncologyAnalyzer.InvarMolecule(true, ShortLen, 0.0, SizeBg) };

        Assert.Throws<ArgumentException>(
            () => OncologyAnalyzer.EstimateInvarSignalWithSize(mols, ShortTumourProfile()),
            "All tumour AF = 0 => no informative molecule.");
    }

    #endregion

    #region FragmentSizeProfile.FromKernelDensity (INVAR2 KDE-smoothed fragment-size weighting)

    // Reference values: original INVAR2 estimate_real_length_probability (R/shared/detectionFunctions.R) with density.default
    // of R trunk (R >= 4.4 kernel lattice), tools/review/oracles/B25/mrd_invar2_oracle.R. The R code integrates numerically
    // (integrate, rel.tol 1.2e-4); the C# integral of the same piecewise-linear density is exact, hence the 1e-6 tolerance.
    private const double RIntegrateTolerance = 1e-6;
    private static readonly int[] KdeProbeLengths = { 60, 118, 120, 121, 122, 150, 170, 180, 300 };

    private static Dictionary<int, int> CohortCounts(Func<int, double> expected) =>
        Enumerable.Range(90, 111).ToDictionary(l => l, l => (int)Math.Round(expected(l)));

    private static double Dnorm(double x, double mean, double sd) =>
        Seqeron.Genomics.Infrastructure.StatisticsHelper.NormalPDF(x, mean, sd);

    // Pooled length counts of a synthetic cohort: mutant cfDNA around 145 and 100 bp, wild-type around 167 bp.
    private static readonly Dictionary<int, int> CohortMutantCounts =
        CohortCounts(l => (1000 * Dnorm(l, 145, 14)) + (200 * Dnorm(l, 100, 5)));

    private static readonly Dictionary<int, int> CohortNormalCounts =
        CohortCounts(l => (8000 * Dnorm(l, 167, 11)) + (900 * Dnorm(l, 145, 14)));

    // K1 — length masses for an explicit bandwidth. Half of the reads (length 200) lie outside the window {99..101}; INVAR2 does
    // not renormalise ("Weights take into account the TOTAL number of reads of all sizes"), so they lower every mass.
    [Test]
    public void FromKernelDensity_ExplicitBandwidth_MatchesInvar2AndIsNotRenormalised()
    {
        var counts = new Dictionary<int, int> { [100] = 1, [200] = 1 };
        OncologyAnalyzer.FragmentSizeProfile profile = OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(
            counts, counts, bandwidth: 0.5, minLength: 99, maxLength: 101);

        Assert.Multiple(() =>
        {
            Assert.That(profile.MutantProbability(99), Is.EqualTo(0.078671028409079968).Within(RIntegrateTolerance));
            Assert.That(profile.MutantProbability(100), Is.EqualTo(0.34130510522680207).Within(RIntegrateTolerance));
            Assert.That(profile.MutantProbability(101), Is.EqualTo(0.078671028409079871).Within(RIntegrateTolerance));
        });
    }

    // K2 — the default (Silverman bandwidth x 0.03) and the pipeline smoothing (0.25) against INVAR2, both profiles.
    [TestCase(0.03, true, new[] { 3.1e-19, 0.0034986945289315332, 0.0050299539053730389, 0.0057461069098559631, 0.0060068656568921831, 0.022515659188825272, 0.0050442433139816154, 0.00084255158786815799, 5e-20 })]
    [TestCase(0.03, false, new[] { 4.4e-19, 0.00044900059045490152, 0.00057965705312902345, 0.00067315591520403467, 0.00078641141304998591, 0.012584820665594885, 0.032001770499969454, 0.016354222237990983, 2.3e-18 })]
    [TestCase(0.25, true, new[] { 0, 0.0039699661323612185, 0.0050434036477393553, 0.0056682499644294115, 0.006341900699248405, 0.021994135143004891, 0.0050236293715717169, 0.0011021776915845216, 0 })]
    [TestCase(0.25, false, new[] { 0, 0.00047840486714622753, 0.00062063431929076885, 0.0007011635995939642, 0.00078750245726779268, 0.012970916091761368, 0.031170277857846464, 0.016539027189276252, 0 })]
    public void FromKernelDensity_CohortCounts_MatchInvar2(double adjust, bool mutant, double[] expected)
    {
        OncologyAnalyzer.FragmentSizeProfile profile = OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(
            CohortMutantCounts, CohortNormalCounts, bandwidthAdjust: adjust);

        double[] actual = Array.ConvertAll(
            KdeProbeLengths, l => mutant ? profile.MutantProbability(l) : profile.NormalProbability(l));

        Assert.That(actual, Is.EqualTo(expected).Within(RIntegrateTolerance));
    }

    // K2b — the default smoothing is the INVAR2 function/script default 0.03.
    [Test]
    public void FromKernelDensity_DefaultSmoothing_IsInvar2Default()
    {
        OncologyAnalyzer.FragmentSizeProfile byDefault =
            OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(CohortMutantCounts, CohortNormalCounts);

        Assert.That(byDefault.MutantProbability(150), Is.EqualTo(0.022515659188825272).Within(RIntegrateTolerance));
    }

    // K2c — reads outside the window keep their weight and their influence on the bandwidth.
    [Test]
    public void FromKernelDensity_LengthOutsideWindow_LowersTotalMass()
    {
        var counts = new Dictionary<int, int> { [40] = 50, [100] = 30, [120] = 20 };
        OncologyAnalyzer.FragmentSizeProfile profile =
            OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(counts, counts, bandwidthAdjust: 0.25);

        Assert.Multiple(() =>
        {
            Assert.That(profile.MutantProbability(118), Is.EqualTo(0.013857351212171132).Within(RIntegrateTolerance));
            Assert.That(profile.MutantProbability(120), Is.EqualTo(0.014757686490218722).Within(RIntegrateTolerance));
            Assert.That(Enumerable.Range(60, 241).Sum(profile.MutantProbability),
                Is.EqualTo(0.50007638849001101).Within(1e-5), "Only the reads near the window contribute mass.");
        });
    }

    // K3 — the smoothed density is unimodal around a single observed mode: strictly increasing up to the mode and
    // strictly decreasing after it (the Gaussian kernel of a single bump is monotone on each side of its centre).
    [Test]
    public void FromKernelDensity_SingleMode_IsUnimodalAroundTheMode()
    {
        // One dominant length (130) carries all the mass; a single Gaussian bump => unimodal smoothed profile.
        var counts = new Dictionary<int, int> { [129] = 1, [130] = 100, [131] = 1 };
        OncologyAnalyzer.FragmentSizeProfile profile = OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(
            counts, counts, bandwidth: 8.0, minLength: 100, maxLength: 160);

        const int mode = 130;
        Assert.Multiple(() =>
        {
            // Strictly increasing approaching the mode from below.
            for (int len = 110; len < mode; len++)
            {
                Assert.That(profile.MutantProbability(len + 1), Is.GreaterThan(profile.MutantProbability(len)),
                    $"KDE mass should increase toward the mode at {len + 1}.");
            }

            // Strictly decreasing after the mode.
            for (int len = mode; len < 150; len++)
            {
                Assert.That(profile.MutantProbability(len + 1), Is.LessThan(profile.MutantProbability(len)),
                    $"KDE mass should decrease past the mode at {len + 1}.");
            }
        });
    }

    // K4 — smoothing spreads mass onto lengths the raw discrete histogram leaves at zero: a length with no observed
    // count gets a positive smoothed weight, whereas the default discrete profile would fall back to the flat
    // uniform 1/((max-min)+1). This is the qualitative difference the KDE introduces (sparse-bin smoothing).
    [Test]
    public void FromKernelDensity_SparseHistogram_SmoothsMassOntoEmptyBins()
    {
        var counts = new Dictionary<int, int> { [120] = 50, [170] = 50 };
        const int min = 60;
        const int max = 300;

        OncologyAnalyzer.FragmentSizeProfile kde = OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(
            counts, counts, bandwidth: 6.0, minLength: min, maxLength: max);
        var discrete = new OncologyAnalyzer.FragmentSizeProfile(counts, counts, min, max);

        // A length adjacent to an observed bin but with zero count.
        const int emptyAdjacent = 122;
        double discreteUniform = 1.0 / ((max - min) + 1);

        Assert.Multiple(() =>
        {
            Assert.That(kde.MutantProbability(emptyAdjacent), Is.GreaterThan(0.0),
                "KDE gives an unobserved length near a populated bin a positive smoothed weight.");
            // The discrete profile returns the flat uniform fall-back for the unobserved length...
            Assert.That(discrete.MutantProbability(emptyAdjacent), Is.EqualTo(discreteUniform).Within(1e-12),
                "The default discrete profile falls back to the flat uniform weight for an unobserved length.");
            // ...while the KDE weight near a mode is well above that flat uniform value.
            Assert.That(kde.MutantProbability(emptyAdjacent), Is.GreaterThan(discreteUniform),
                "Near a populated mode, the KDE weight exceeds the flat uniform discrete fall-back.");
        });
    }

    // K5 — automatic bandwidth, small sample with a gap: adjust 0.3 vs 1.5 against INVAR2.
    [TestCase(0.3, new[] { 0, 0.048163562141613117, 0.054102337785556953, 0.053873239134499144, 0.0514987854837229, 8.0013104262549989e-10, 0.0033273400048787244, 0.027277830901773697, 0 })]
    [TestCase(1.5, new[] { 0.00049560109860365673, 0.011113300163298701, 0.011213518873344751, 0.011239285090507051, 0.011248491327300755, 0.0077616670680812861, 0.0063914812296192829, 0.0060167366092111069, 2.6933786289657653e-08 })]
    public void FromKernelDensity_AutoBandwidth_MatchesInvar2(double adjust, double[] expected)
    {
        var counts = new Dictionary<int, int> { [120] = 60, [121] = 40, [180] = 50 };
        OncologyAnalyzer.FragmentSizeProfile profile =
            OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(counts, counts, bandwidthAdjust: adjust);

        Assert.That(Array.ConvertAll(KdeProbeLengths, profile.NormalProbability), Is.EqualTo(expected).Within(RIntegrateTolerance));
    }

    // K6 — a KDE profile drops into EstimateInvarSignalWithSize unchanged: short tumour fragments still raise the
    // GLRT above a flat-profile baseline, confirming the smoothed weights keep the with-RL likelihood meaningful.
    [Test]
    public void FromKernelDensity_UsedInWithSizeGlrt_ShortTumourFragmentsRaiseLikelihood()
    {
        // Tumour short-enriched (mode ~120), normal long-enriched (mode ~170).
        var mutantCounts = new Dictionary<int, int> { [118] = 30, [120] = 50, [122] = 20 };
        var normalCounts = new Dictionary<int, int> { [168] = 30, [170] = 50, [172] = 20 };
        OncologyAnalyzer.FragmentSizeProfile kde = OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(
            mutantCounts, normalCounts, bandwidth: 8.0, minLength: 60, maxLength: 300);

        var mols = new List<OncologyAnalyzer.InvarMolecule>();
        void Add(bool mut, int len, int n)
        {
            for (int i = 0; i < n; i++)
            {
                mols.Add(new OncologyAnalyzer.InvarMolecule(mut, len, 0.4, 0.002));
            }
        }

        Add(mut: true, 120, 10);
        Add(mut: true, 170, 2);
        Add(mut: false, 120, 38);
        Add(mut: false, 170, 150);

        OncologyAnalyzer.InvarSignalResult sized = OncologyAnalyzer.EstimateInvarSignalWithSize(mols, kde);

        // No-size baseline on the same molecules (one locus per molecule, depth 1).
        var noSizeLoci = new List<OncologyAnalyzer.InvarLocus>();
        foreach (OncologyAnalyzer.InvarMolecule m in mols)
        {
            noSizeLoci.Add(IL(m.IsMutant ? 1 : 0, 1, m.TumorAlleleFraction, m.BackgroundErrorRate));
        }

        OncologyAnalyzer.InvarSignalResult noSize = OncologyAnalyzer.EstimateInvarSignal(noSizeLoci);

        Assert.That(sized.LikelihoodRatio, Is.GreaterThan(noSize.LikelihoodRatio),
            "A KDE-smoothed short-tumour profile raises the with-RL GLRT above the no-size baseline.");
    }

    // K7 — null count maps => ArgumentNullException.
    [Test]
    public void FromKernelDensity_NullCounts_Throws()
    {
        var counts = new Dictionary<int, int> { [120] = 1, [130] = 1 };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(
                () => OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(null!, counts),
                "Null mutant counts are invalid.");
            Assert.Throws<ArgumentNullException>(
                () => OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(counts, null!),
                "Null normal counts are invalid.");
        });
    }

    // K8 — non-positive bandwidth / adjust and an invalid window raise ArgumentOutOfRangeException.
    [Test]
    public void FromKernelDensity_InvalidParameters_Throws()
    {
        var counts = new Dictionary<int, int> { [120] = 1, [130] = 1 };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(counts, counts, bandwidth: 0.0),
                "Zero bandwidth is invalid.");
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(counts, counts, bandwidthAdjust: 0.0),
                "Zero bandwidth adjust is invalid.");
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(
                    counts, counts, minLength: 300, maxLength: 60),
                "maxLength < minLength is an invalid window.");
        });
    }

    // K9 — INVAR2 estimate_real_length_probability: `probability <- 0` unless length(counts) > 1.
    [Test]
    public void FromKernelDensity_SingleLength_HasZeroProbability()
    {
        var single = new Dictionary<int, int> { [120] = 100 };
        OncologyAnalyzer.FragmentSizeProfile profile =
            OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(single, CohortNormalCounts);

        Assert.That(Enumerable.Range(60, 241).Select(profile.MutantProbability), Is.All.Zero);
    }

    // K10 — several lengths without a molecule: INVAR2 stops ("Cannot create weights").
    [Test]
    public void FromKernelDensity_NoMolecules_Throws()
    {
        var none = new Dictionary<int, int> { [120] = 0, [130] = 0 };

        Assert.Throws<ArgumentException>(
            () => OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(CohortMutantCounts, none));
    }

    // K11 — calculateLikelihoodRatioForSampleWithSize end to end, with/without leave-one-out counts, both weighting modes.
    [TestCase(0.03, false, false, 0.28007835002770065, 0.17162797040673858)]
    [TestCase(0.03, true, false, 0.1551838814379991, 0.088342887174695295)]
    [TestCase(0.25, false, false, 0.27099972078385104, 0.16658426958404615)]
    [TestCase(0.25, true, false, 0.25027322142630659, 0.15290062858366485)]
    [TestCase(0.03, false, true, 0.2374926105199906, 0.14550352194195912)]
    [TestCase(0.03, true, true, 0.17975362571271258, 0.14347297479449872)]
    [TestCase(0.25, false, true, 0.23441004407259669, 0.14555415431579977)]
    [TestCase(0.25, true, true, 0.22690087664428837, 0.14532045529559245)]
    public void EstimateInvarSignalWithSize_KernelProfile_MatchesInvar2(
        double smoothing, bool leaveOneOut, bool onlyWeighMutants, double expectedLr, double expectedP)
    {
        List<OncologyAnalyzer.InvarMolecule> molecules = ShortTumourMolecules();
        IReadOnlyDictionary<int, int> mutantCounts = leaveOneOut
            ? OncologyAnalyzer.FragmentSizeProfile.ExcludeSampleMutantMolecules(CohortMutantCounts, molecules)
            : CohortMutantCounts;
        OncologyAnalyzer.FragmentSizeProfile profile = OncologyAnalyzer.FragmentSizeProfile.FromKernelDensity(
            mutantCounts, CohortNormalCounts, bandwidthAdjust: smoothing);

        OncologyAnalyzer.InvarSignalResult result = OncologyAnalyzer.EstimateInvarSignalWithSize(
            molecules, profile, onlyWeighMutants: onlyWeighMutants);

        Assert.Multiple(() =>
        {
            Assert.That(result.LikelihoodRatio, Is.EqualTo(expectedLr).Within(1e-6));
            Assert.That(result.EstimatedTumorFraction, Is.EqualTo(expectedP).Within(1e-6));
        });
    }

    // K12 — leaveOneOutFilter: one read less per mutant molecule, never below 0, wild-type molecules ignored.
    [Test]
    public void ExcludeSampleMutantMolecules_SubtractsMutantMoleculesOnly()
    {
        var pooled = new Dictionary<int, int> { [120] = 25, [170] = 1, [180] = 7 };

        IReadOnlyDictionary<int, int> remaining =
            OncologyAnalyzer.FragmentSizeProfile.ExcludeSampleMutantMolecules(pooled, ShortTumourMolecules());

        Assert.That(remaining, Is.EquivalentTo(new Dictionary<int, int> { [120] = 15, [170] = 0, [180] = 7 }));
    }

    #endregion

    #region SuppressOutlierLoci (INVAR patient-specific outlier suppression)

    // OS1 — a planted high-signal locus among background-only loci is flagged as an outlier and removed,
    // recovering the true (background-only) signal. Reference (Python port of INVAR2 repolish, Evidence
    // OUTLIER dataset): 9 clean loci (1 mutant read / 1000) + 1 planted locus (50 / 1000), tumour AF 0.4,
    // background 0.001. P_ESTIMATE = 0.001, P_THRESHOLD = 0.05/9 (the 9 loci of the estimate).
    //  tail(1,1000,0.001) = 0.6323 > 0.0056 => clean loci PASS (not outliers);
    //  tail(50,1000,0.001) = 3.73e-66 <= 0.0056 => planted locus flagged as outlier.
    [Test]
    public void SuppressOutlierLoci_PlantedHighSignalLocus_FlaggedAndRemoved()
    {
        var loci = new List<OncologyAnalyzer.InvarLocus>();
        for (int i = 0; i < 9; i++)
        {
            loci.Add(IL(1, 1000, 0.4, 0.001));
        }

        loci.Add(IL(50, 1000, 0.4, 0.001)); // planted outlier

        IReadOnlyList<OncologyAnalyzer.InvarOutlierResult> results = OncologyAnalyzer.SuppressOutlierLoci(loci);

        Assert.Multiple(() =>
        {
            for (int i = 0; i < 9; i++)
            {
                Assert.That(results[i].IsOutlier, Is.False,
                    $"Clean locus {i} (1/1000) is consistent with the null estimate => not an outlier.");
            }

            Assert.That(results[9].IsOutlier, Is.True,
                "Planted locus (50/1000) is far above the null ctDNA estimate => flagged as an outlier.");
            Assert.That(results[9].BinomialTailProbability, Is.EqualTo(3.7264670792676273e-66).Within(1e-72),
                "One-sided binomial tail P(X>=50 | n=1000, p=0.001) matches the INVAR2 binom.test reference.");
            Assert.That(results[0].BinomialTailProbability, Is.EqualTo(0.6323045752290356).Within(1e-9),
                "One-sided binomial tail P(X>=1 | n=1000, p=0.001) matches the INVAR2 binom.test reference.");
        });
    }

    // OS2 — IMAFv2 recovered after dropping the flagged outlier locus equals the clean-only IMAFv2.
    [Test]
    public void SuppressOutlierLoci_RemovingOutlier_RecoversCleanSignal()
    {
        var loci = new List<OncologyAnalyzer.InvarLocus>();
        for (int i = 0; i < 9; i++)
        {
            loci.Add(IL(1, 1000, 0.4, 0.001));
        }

        loci.Add(IL(50, 1000, 0.4, 0.001));

        IReadOnlyList<OncologyAnalyzer.InvarOutlierResult> results = OncologyAnalyzer.SuppressOutlierLoci(loci);

        var kept = new List<OncologyAnalyzer.InvarLocus>();
        foreach (OncologyAnalyzer.InvarOutlierResult r in results)
        {
            if (!r.IsOutlier)
            {
                kept.Add(r.Locus);
            }
        }

        double imafWithOutlier = OncologyAnalyzer.IntegratedMutantAlleleFractionV2(loci);
        double imafCleaned = OncologyAnalyzer.IntegratedMutantAlleleFractionV2(kept);

        Assert.Multiple(() =>
        {
            Assert.That(kept, Has.Count.EqualTo(9), "Only the planted outlier is removed.");
            // Clean loci have VAF 0.001 == background => background-subtracted signal is 0.
            Assert.That(imafCleaned, Is.EqualTo(0.0).Within(1e-12),
                "After outlier removal the residual signal is pure background => IMAFv2 = 0.");
            Assert.That(imafWithOutlier, Is.GreaterThan(imafCleaned),
                "The outlier inflated IMAFv2 before suppression.");
        });
    }

    // OS2b — verdicts and tails of the original INVAR2 repolish (one row per read).
    //  weightDepth: P = sum(alt*AF)/sum(depth*AF) = 0.00146214, reads weigh the mean, not loci.
    //  threshold: alpha is divided by the 3 loci of the estimate (0.0167), not by all 4 (0.0125): tail 0.01433 is an outlier.
    //  noMutant: no mutant read in the estimate => P = 0 and any locus with a mutant read is an outlier.
    private static IEnumerable<TestCaseData> RepolishCases()
    {
        yield return new TestCaseData(
            new[] { IL(5, 2000, 0.9, 0.002), IL(1, 300, 0.1, 0.002), IL(2, 4000, 0.5, 0.002) }, 0.01,
            new[] { false, false, false }, new[] { 0.17204948798124398, 0.35529555307269228, 0.98030824326671495 }).SetName("weightDepth");
        yield return new TestCaseData(
            new[] { IL(1, 1000, 0.4, 0.001), IL(1, 1000, 0.4, 0.001), IL(1, 1000, 0.4, 0.001), IL(3, 500, 0.4, 0.001) }, 0.005,
            new[] { false, false, false, true },
            new[] { 0.63230457522903594, 0.63230457522903594, 0.63230457522903594, 0.014330797584368954 }).SetName("threshold");
        yield return new TestCaseData(
            new[] { IL(0, 1000, 0.4, 0.001), IL(0, 1000, 0.4, 0.001), IL(1, 50, 0.4, 0.001) }, 0.01,
            new[] { false, false, true }, new[] { 1.0, 1.0, 0.0 }).SetName("noMutant");
        yield return new TestCaseData(
            new[] { IL(4, 4000, 0.1, 0.0005), IL(0, 100, 0.9, 0.0005), IL(1, 2000, 0.5, 0.0005), IL(3, 300, 0.4, 0.0005) }, 0.01,
            new[] { false, false, false, false }, new[] { 0.9904943279740086, 1, 0.99364805715078863, 0.041348996599593901 }).SetName("emDominates");
        yield return new TestCaseData(
            new[] { IL(1, 1000, 0.4, 0.0) with { BackgroundDepth = 20000 }, IL(2, 1000, 0.4, 0.0005), IL(0, 1000, 0.4, 0.0) with { BackgroundDepth = 20000 } }, 0.01,
            new[] { false, false, false }, new[] { 0.82660154348140746, 0.52251283489485223, 1.0 }).SetName("zeroBackground");
        yield return new TestCaseData(
            new[] { IL(1, 1000, 0.4, 0.001), IL(1, 1000, 0.4, 0.001), IL(9, 1000, 0.4, 0.001) with { LocusNoisePass = false } }, 0.01,
            new[] { false, false, true }, new[] { 0.63230457522903594, 0.63230457522903594, 1.0936095204800182e-06 }).SetName("failedFilter");
        yield return new TestCaseData(
            new[] { IL(30, 1000, 0.4, 0.001), IL(0, 1, 0.4, 0.001) with { LocusNoisePass = false } }, 1e-7,
            new[] { true, true }, new[] { 0.0, 1.0 }).SetName("noLocusSelected");
    }

    [TestCaseSource(nameof(RepolishCases))]
    public void SuppressOutlierLoci_MatchesInvar2Repolish(
        OncologyAnalyzer.InvarLocus[] loci, double afThreshold, bool[] outlier, double[] tails)
    {
        IReadOnlyList<OncologyAnalyzer.InvarOutlierResult> results =
            OncologyAnalyzer.SuppressOutlierLoci(loci, alleleFrequencyThreshold: afThreshold);

        Assert.Multiple(() =>
        {
            Assert.That(results.Select(r => r.IsOutlier), Is.EqualTo(outlier));
            Assert.That(results.Select(r => r.Locus.OutlierPass), Is.EqualTo(outlier.Select(o => !o)));
            for (int i = 0; i < tails.Length; i++)
            {
                Assert.That(results[i].BinomialTailProbability, Is.EqualTo(tails[i]).Within(tails[i] * 1e-10), $"locus {i}");
            }
        });
    }

    // OS3 — null loci => ArgumentNullException.
    [Test]
    public void SuppressOutlierLoci_Null_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.SuppressOutlierLoci(null!),
            "Null loci collection is invalid.");
    }

    // OS4 — empty loci => ArgumentException.
    [Test]
    public void SuppressOutlierLoci_Empty_Throws()
    {
        Assert.Throws<ArgumentException>(
            () => OncologyAnalyzer.SuppressOutlierLoci(Array.Empty<OncologyAnalyzer.InvarLocus>()),
            "Cannot suppress outliers in an empty locus set.");
    }

    // OS5 — out-of-range suppression α => ArgumentOutOfRangeException.
    [Test]
    public void SuppressOutlierLoci_InvalidAlpha_Throws()
    {
        var loci = new[] { IL(1, 1000, 0.4, 0.001) };

        Assert.Throws<ArgumentOutOfRangeException>(
            () => OncologyAnalyzer.SuppressOutlierLoci(loci, outlierSuppression: 0.0),
            "Outlier suppression α must be in (0, 1].");
    }

    #endregion

    #region EstimateLocusBackground / locus-noise & both-strands filtering (INVAR createLociErrorRateTable)

    private static OncologyAnalyzer.ControlLocusObservation Ctrl(string id, int altF, int altR, int dp) =>
        new(id, altF, altR, dp);

    // Builds a panel of control observations: `withSignal` samples carry `altPerSignal` alt reads (split as
    // forward+reverse), the rest carry none; every sample has depth `depth`.
    private static List<OncologyAnalyzer.ControlLocusObservation> Controls(
        int total, int withSignal, int altPerSignal, int depth)
    {
        var obs = new List<OncologyAnalyzer.ControlLocusObservation>();
        for (int i = 0; i < total; i++)
        {
            int alt = i < withSignal ? altPerSignal : 0;
            int f = alt / 2;
            int r = alt - f;
            obs.Add(Ctrl($"C{i}", f, r, depth));
        }

        return obs;
    }

    // LN1 — a clean locus (signal in 1/20 controls, low pooled background AF) passes the locus-noise filter.
    // Reference (Evidence FINAL LOCUS-NOISE): bg = 1/20000 = 5e-5, signalFrac = 0.05 < 0.1 => PASS.
    [Test]
    public void EstimateLocusBackground_CleanLocus_PassesNoiseFilter()
    {
        List<OncologyAnalyzer.ControlLocusObservation> controls = Controls(total: 20, withSignal: 1, altPerSignal: 1, depth: 1000);

        OncologyAnalyzer.LocusErrorRate result = OncologyAnalyzer.EstimateLocusBackground(controls);

        Assert.Multiple(() =>
        {
            Assert.That(result.BackgroundErrorRate, Is.EqualTo(5e-5).Within(1e-12),
                "BACKGROUND_AF = sum(alt)/sum(DP) = 1/20000 = 5e-5 (INVAR2 createLociErrorRateTable).");
            Assert.That(result.ControlSamplesWithSignal, Is.EqualTo(1), "One control sample carries an alt read.");
            Assert.That(result.LocusNoisePass, Is.True,
                "signalFrac 0.05 < 0.1 AND bg 5e-5 < 0.01 => locus passes the noise filter.");
        });
    }

    // LN2 — a recurrently noisy locus (signal in 5/20 = 0.25 of controls) fails the noise filter.
    [Test]
    public void EstimateLocusBackground_RecurrentSignal_FailsNoiseFilter()
    {
        List<OncologyAnalyzer.ControlLocusObservation> controls = Controls(total: 20, withSignal: 5, altPerSignal: 1, depth: 1000);

        OncologyAnalyzer.LocusErrorRate result = OncologyAnalyzer.EstimateLocusBackground(controls);

        Assert.Multiple(() =>
        {
            Assert.That(result.ControlSamplesWithSignal, Is.EqualTo(5), "Five control samples carry signal.");
            Assert.That(result.LocusNoisePass, Is.False,
                "signalFrac 0.25 >= 0.1 => recurrent control signal => blacklisted (LOCUS_NOISE.PASS = false).");
        });
    }

    // LN3 — a high-background locus (pooled control AF above the max) fails the noise filter even when signal
    // is in few samples. Reference: 250 alt / 20000 = 0.0125 > 0.01 => fail.
    [Test]
    public void EstimateLocusBackground_HighBackgroundAf_FailsNoiseFilter()
    {
        List<OncologyAnalyzer.ControlLocusObservation> controls = Controls(total: 20, withSignal: 1, altPerSignal: 250, depth: 1000);

        OncologyAnalyzer.LocusErrorRate result = OncologyAnalyzer.EstimateLocusBackground(controls);

        Assert.Multiple(() =>
        {
            Assert.That(result.BackgroundErrorRate, Is.EqualTo(0.0125).Within(1e-12),
                "BACKGROUND_AF = 250/20000 = 0.0125 (INVAR2).");
            Assert.That(result.LocusNoisePass, Is.False,
                "bg 0.0125 >= max 0.01 => locus fails the noise filter.");
        });
    }

    // LN4 — the estimated background rate from clean controls equals the injected control error rate.
    // 20 controls each depth 1000 with 2 alt reads => injected error 0.002; pooled bg = 40/20000 = 0.002.
    [Test]
    public void EstimateLocusBackground_CleanControls_RecoversInjectedErrorRate()
    {
        const double injectedError = 0.002;
        List<OncologyAnalyzer.ControlLocusObservation> controls = Controls(total: 20, withSignal: 20, altPerSignal: 2, depth: 1000);

        OncologyAnalyzer.LocusErrorRate result = OncologyAnalyzer.EstimateLocusBackground(controls);

        Assert.That(result.BackgroundErrorRate, Is.EqualTo(injectedError).Within(1e-12),
            "Pooled control allele fraction recovers the injected per-locus background error rate (0.002).");
    }

    // LN5 — null control observations => ArgumentNullException.
    [Test]
    public void EstimateLocusBackground_Null_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.EstimateLocusBackground(null!),
            "Null control observations are invalid.");
    }

    // LN6 — empty control observations => ArgumentException.
    [Test]
    public void EstimateLocusBackground_Empty_Throws()
    {
        Assert.Throws<ArgumentException>(
            () => OncologyAnalyzer.EstimateLocusBackground(Array.Empty<OncologyAnalyzer.ControlLocusObservation>()),
            "At least one control observation is required.");
    }

    // LN7 — samples are counted with n_distinct(SAMPLE_ID): 20 observations of one sample are one sample.
    // R: BACKGROUND_AF = 2/29000, N_SAMPLES = 10, N_SAMPLES_WITH_SIGNAL = 1, DP_SUM = 29000; 1/10 is not < 0.1 => fail
    // (counting observations gives 2/29 < 0.1 => pass).
    [Test]
    public void EstimateLocusBackground_RepeatedSampleId_CountsDistinctSamples()
    {
        IEnumerable<OncologyAnalyzer.ControlLocusObservation> controls =
            Enumerable.Range(0, 20).Select(i => Ctrl("A", i < 2 ? 1 : 0, 0, 1000))
                .Concat(Enumerable.Range(1, 9).Select(i => Ctrl($"B{i}", 0, 0, 1000)));

        OncologyAnalyzer.LocusErrorRate result = OncologyAnalyzer.EstimateLocusBackground(controls);

        Assert.Multiple(() =>
        {
            Assert.That(result.BackgroundErrorRate, Is.EqualTo(6.8965517241379313e-05).Within(1e-18));
            Assert.That(result.ControlSampleCount, Is.EqualTo(10));
            Assert.That(result.ControlSamplesWithSignal, Is.EqualTo(1));
            Assert.That(result.BackgroundDepth, Is.EqualTo(29000));
            Assert.That(result.LocusNoisePass, Is.False);
        });
    }

    // LN8 — no control coverage: R gives BACKGROUND_AF = NaN, LOCUS_NOISE.PASS = NA, and filter() drops the locus.
    [Test]
    public void EstimateLocusBackground_NoControlCoverage_DoesNotPass()
    {
        OncologyAnalyzer.LocusErrorRate result =
            OncologyAnalyzer.EstimateLocusBackground(new[] { Ctrl("A", 0, 0, 0), Ctrl("B", 0, 0, 0) });

        Assert.Multiple(() =>
        {
            Assert.That(result.BackgroundErrorRate, Is.NaN);
            Assert.That(result.LocusNoisePass, Is.False);
        });
    }

    [Test]
    public void EstimateLocusBackground_MissingSampleId_Throws() =>
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.EstimateLocusBackground(new[] { Ctrl(null!, 0, 0, 10) }));

    // BS1 — both-strands filter: alt on both strands passes; alt on a single strand fails; no alt passes.
    // Reference (INVAR2): BOTH_STRANDS.PASS = ALT_F > 0 & ALT_R > 0 | AF == 0.
    [Test]
    public void PassesBothStrandsFilter_StrandSupport_MatchesInvarRule()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.PassesBothStrandsFilter(3, 2), Is.True,
                "Alt on both strands (3 fwd, 2 rev) => passes (INVAR2 BOTH_STRANDS.PASS).");
            Assert.That(OncologyAnalyzer.PassesBothStrandsFilter(3, 0), Is.False,
                "Alt only on the forward strand => strand-biased => fails.");
            Assert.That(OncologyAnalyzer.PassesBothStrandsFilter(0, 4), Is.False,
                "Alt only on the reverse strand => strand-biased => fails.");
            Assert.That(OncologyAnalyzer.PassesBothStrandsFilter(0, 0), Is.True,
                "No alt reads (AF == 0) => passes (nothing to be strand-biased).");
        });
    }

    #endregion

    #region EstimateContextBackgrounds / contamination risk / detection cut-off (INVAR2)

    private static OncologyAnalyzer.OffTargetObservation Off(
        char reference, char? alternate, string trinucleotide, int altF, int altR, int depth, bool noisePass = true) =>
        new(reference, alternate, trinucleotide, altF, altR, depth, noisePass);

    // CB1 — original calculateBackgroundError + errorTableComplementaryClasses, type locus_noise.both_strands:
    //  C>T in ACG: 5/15000 merged with G>A in CGT 2/10000 = 7/25000; the strand-biased record is dropped;
    //  C>A only in a noisy record: 0/15000; T>G in ATA 3/1000 merged with the filtered A>C in TAT 0/450.
    [Test]
    public void EstimateContextBackgrounds_MatchesInvar2()
    {
        IReadOnlyDictionary<string, OncologyAnalyzer.InvarContextBackground> rates =
            OncologyAnalyzer.EstimateContextBackgrounds(new[]
            {
                Off('C', null, "ACG", 0, 0, 10000), Off('C', 'T', "ACG", 3, 2, 5000), Off('C', 'T', "ACG", 4, 0, 1000),
                Off('G', 'A', "CGT", 1, 1, 3000), Off('G', null, "CGT", 0, 0, 7000),
                Off('C', 'A', "ACG", 2, 2, 800, noisePass: false),
                Off('T', null, "ATA", 0, 0, 900), Off('T', 'G', "ATA", 1, 2, 100),
                Off('A', 'C', "TAT", 5, 0, 50), Off('A', null, "TAT", 0, 0, 450),
            });

        Assert.That(rates.Values, Is.EquivalentTo(new[]
        {
            new OncologyAnalyzer.InvarContextBackground("A[C>A]G", 0, 15000, 0.0),
            new OncologyAnalyzer.InvarContextBackground("A[C>T]G", 7, 25000, 7.0 / 25000),
            new OncologyAnalyzer.InvarContextBackground("A[T>G]A", 3, 1450, 3.0 / 1450),
        }));
    }

    // CB2 — a class whose trinucleotide has no passing record has no rate (NA in R).
    [Test]
    public void EstimateContextBackgrounds_NoPassingRecord_OmitsClass()
    {
        Assert.That(OncologyAnalyzer.EstimateContextBackgrounds(new[] { Off('C', 'T', "ACG", 4, 0, 1000) }), Is.Empty);
    }

    [Test]
    public void EstimateContextBackgrounds_InvalidInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.EstimateContextBackgrounds(null!));
            foreach (OncologyAnalyzer.OffTargetObservation bad in new[]
                     { Off('C', 'T', "AGG", 0, 0, 1), Off('C', 'C', "ACG", 0, 0, 1), Off('C', 'N', "ACG", 0, 0, 1), Off('C', 'T', "AC", 0, 0, 1) })
            {
                Assert.Throws<ArgumentException>(() => OncologyAnalyzer.EstimateContextBackgrounds(new[] { bad }));
            }
        });
    }

    // CR1 — getContaminatedSamples: pooled AF > threshold (strict) over loci that pass noise and strand filters.
    [Test]
    public void IsInvarContaminationRisk_PooledFractionAboveThreshold()
    {
        OncologyAnalyzer.InvarLocus noisy = IL(500, 1000, 0.4, 0.001) with { LocusNoisePass = false };

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.IsInvarContaminationRisk(new[] { IL(21, 1000, 0.4, 0.001), IL(0, 1000, 0.4, 0.001) }), Is.True);
            Assert.That(OncologyAnalyzer.IsInvarContaminationRisk(new[] { IL(20, 1000, 0.4, 0.001), IL(0, 1000, 0.4, 0.001), noisy }), Is.False);
            Assert.That(OncologyAnalyzer.IsInvarContaminationRisk(Array.Empty<OncologyAnalyzer.InvarLocus>()), Is.False);
        });
    }

    private static readonly double[] ControlScores = { 0, 0, 0.001, 0.0002, 0, 0.003, 0.0005, 0, 0.0009, 0.004 };
    private static readonly double[] PatientScores = { 0.002, 0.01, 0.0004, 0.03, 0.0008 };

    private static IEnumerable<OncologyAnalyzer.InvarScoreObservation> Scores(double[] scores, params long[] depths) =>
        scores.Select((s, i) => new OncologyAnalyzer.InvarScoreObservation(s, true, depths[i % depths.Length]));

    // DC1 — original cutPointGLRT with OptimalCutpoints 1.1-5 (MaxSpSe).
    [Test]
    public void CalibrateInvarDetectionThreshold_MatchesInvar2CutPoint()
    {
        OncologyAnalyzer.InvarDetectionCutoff all = OncologyAnalyzer.CalibrateInvarDetectionThreshold(
            Scores(PatientScores, 50_000), Scores(ControlScores, 60_000));
        OncologyAnalyzer.InvarDetectionCutoff byDepth = OncologyAnalyzer.CalibrateInvarDetectionThreshold(
            Scores(PatientScores, 50_000, 70_000, 90_000, 50_000, 60_000),
            Scores(ControlScores, 40_000, 60_000, 60_000, 60_000, 40_000, 60_000, 60_000, 60_000, 60_000, 40_000));

        Assert.Multiple(() =>
        {
            Assert.That(all.ScoreThreshold, Is.EqualTo(0.0013999999999999985).Within(1e-15));
            Assert.That(all.Specificity, Is.EqualTo(0.8).Within(1e-15));
            Assert.That(byDepth.ScoreThreshold, Is.EqualTo(0.0012857142857142846).Within(1e-15), "Controls shallower than every patient are left out.");
            Assert.That(byDepth.Specificity, Is.EqualTo(6.0 / 7).Within(1e-15));
        });
    }

    // DC2 — all controls at 0: threshold 1e-31, so only a positive score is detected; scores without mutant reads count as 0.
    [Test]
    public void CalibrateInvarDetectionThreshold_ZeroControls_UsesTinyThreshold()
    {
        var controls = new OncologyAnalyzer.InvarScoreObservation[]
            { new(0.5, false, 60_000), new(0, true, 60_000), new(9, true, 20_000) };

        OncologyAnalyzer.InvarDetectionCutoff cutoff = OncologyAnalyzer.CalibrateInvarDetectionThreshold(
            Scores(new[] { 0.002, 0.01 }, 15_000), controls);

        Assert.Multiple(() =>
        {
            Assert.That(cutoff.ScoreThreshold, Is.EqualTo(1e-31).Within(1e-45));
            Assert.That(cutoff.Specificity, Is.EqualTo(1.0));
        });
    }

    // DC3 — INVAR2 singleIteration: score 1 is the sample itself, scores 2..10 are bootstrap resamples of the same size.
    [Test]
    public void ScoreInvarControl_FirstScoreIsTheSample_OthersAreResamples()
    {
        List<OncologyAnalyzer.InvarMolecule> molecules = ShortTumourMolecules();

        IReadOnlyList<OncologyAnalyzer.InvarScoreObservation> sized =
            OncologyAnalyzer.ScoreInvarControl(molecules, ShortTumourProfile(), seed: 7);
        IReadOnlyList<OncologyAnalyzer.InvarScoreObservation> again =
            OncologyAnalyzer.ScoreInvarControl(molecules, ShortTumourProfile(), seed: 7);
        IReadOnlyList<OncologyAnalyzer.InvarScoreObservation> noSize =
            OncologyAnalyzer.ScoreInvarControl(molecules, iterations: 1);

        Assert.Multiple(() =>
        {
            Assert.That(sized, Has.Count.EqualTo(10));
            Assert.That(sized[0].Score, Is.EqualTo(0.19691792427890675).Within(1e-12), "INVAR2 value of SW1.");
            Assert.That(sized.Skip(1).Select(s => s.Score), Has.Some.Not.EqualTo(sized[0].Score));
            Assert.That(sized.Select(s => (s.MutantReadsPresent, s.InformativeReads)), Is.All.EqualTo((true, 200L)));
            Assert.That(again, Is.EqualTo(sized), "Same seed, same scores.");
            Assert.That(noSize.Single().Score, Is.EqualTo(OncologyAnalyzer.EstimateInvarSignal(
                new[] { IL(12, 200, SizeAf, SizeBg) }).LikelihoodRatio).Within(1e-12), "Reads of one locus = one locus of that depth.");
        });
    }

    [Test]
    public void ScoreInvarControl_InvalidArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.ScoreInvarControl(null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.ScoreInvarControl(ShortTumourMolecules(), iterations: 0));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.ScoreInvarControl(Array.Empty<OncologyAnalyzer.InvarMolecule>()));
        });
    }

    [Test]
    public void CalibrateInvarDetectionThreshold_NoUsableSample_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalibrateInvarDetectionThreshold(
                Scores(PatientScores, 50_000), Scores(ControlScores, 20_000)));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalibrateInvarDetectionThreshold(
                Array.Empty<OncologyAnalyzer.InvarScoreObservation>(), Scores(ControlScores, 60_000)));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalibrateInvarDetectionThreshold(
                Scores(new[] { double.NaN }, 50_000), Scores(ControlScores, 60_000)));
        });
    }

    #endregion
}
