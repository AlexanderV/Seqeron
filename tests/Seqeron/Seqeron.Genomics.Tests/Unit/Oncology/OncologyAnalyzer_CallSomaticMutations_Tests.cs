using System.Linq;
// ONCO-SOMATIC-001 — Somatic Mutation Calling
// Evidence: docs/Evidence/ONCO-SOMATIC-001-Evidence.md
// TestSpec: tests/TestSpecs/ONCO-SOMATIC-001.md
// Source: Saunders CT et al. (2012). Bioinformatics 28(14):1811–1817. https://doi.org/10.1093/bioinformatics/bts271
//         Yan YH et al. (2021). Sci. Rep. 11:11640. https://doi.org/10.1038/s41598-021-91142-1

using VO = Seqeron.Genomics.Oncology.OncologyAnalyzer.VariantObservation;
using Status = Seqeron.Genomics.Oncology.OncologyAnalyzer.SomaticStatus;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_CallSomaticMutations_Tests
{
    private static VO Make(int tAlt, int tTot, int nAlt, int nTot)
        => new("chr1", 100, "A", "T", tAlt, tTot, nAlt, nTot);

    #region CallSomaticMutations / Classify Tests

    // M1 — Clear somatic: f_t=0.25 ≥ 0.05, f_n=0.00 ≤ 0.01 → Somatic; score = 0.25 − 0.00.
    // Evidence: Saunders 2012 — S={f_t≠f_n}, ref/ref normal.
    [Test]
    public void CallSomaticMutations_HighTumorVafZeroNormal_ClassifiesSomatic()
    {
        var calls = OncologyAnalyzer.CallSomaticMutations(new[] { Make(25, 100, 0, 100) });

        Assert.Multiple(() =>
        {
            Assert.That(calls[0].Status, Is.EqualTo(Status.Somatic), "Present in tumor, absent in normal is somatic");
            Assert.That(calls[0].TumorVaf, Is.EqualTo(0.25).Within(1e-10), "f_t = 25/100");
            Assert.That(calls[0].NormalVaf, Is.EqualTo(0.00).Within(1e-10), "f_n = 0/100");
            Assert.That(calls[0].SomaticScore, Is.EqualTo(0.25).Within(1e-10), "score = f_t - f_n = 0.25");
        });
    }

    // M2 — Germline het: f_t=0.48, f_n=0.50 > 0.01 → Germline; score 0.
    // Evidence: Mutect2 (Benjamin 2019) skips variants present in matched normal.
    [Test]
    public void CallSomaticMutations_PresentInTumorAndNormal_ClassifiesGermline()
    {
        var calls = OncologyAnalyzer.CallSomaticMutations(new[] { Make(48, 100, 50, 100) });

        Assert.Multiple(() =>
        {
            Assert.That(calls[0].Status, Is.EqualTo(Status.Germline), "Present in both tumor and normal is germline");
            Assert.That(calls[0].SomaticScore, Is.EqualTo(0.0).Within(1e-10), "Germline score is 0");
        });
    }

    // M3 — Sub-LoD tumor: f_t=0.02 < 0.05 → NotDetected.
    // Evidence: Yan 2021 — WES VAF LoD = 5%; ≤5% frequently errors.
    [Test]
    public void CallSomaticMutations_TumorVafBelowLimitOfDetection_ClassifiesNotDetected()
    {
        var calls = OncologyAnalyzer.CallSomaticMutations(new[] { Make(2, 100, 0, 100) });

        Assert.Multiple(() =>
        {
            Assert.That(calls[0].Status, Is.EqualTo(Status.NotDetected), "Tumor VAF below 5% LoD is not detected");
            Assert.That(calls[0].SomaticScore, Is.EqualTo(0.0).Within(1e-10), "NotDetected score is 0");
        });
    }

    // M4 — Tumor-only mode: normal total 0 ⇒ f_n=0 → Somatic; score 0.20.
    // Evidence: Mutect2 (Benjamin 2019) — "If we have no matched normal, ℓ_n = 1".
    [Test]
    public void CallSomaticMutations_TumorOnlyNoNormalCoverage_ClassifiesSomatic()
    {
        var calls = OncologyAnalyzer.CallSomaticMutations(new[] { Make(20, 100, 0, 0) });

        Assert.Multiple(() =>
        {
            Assert.That(calls[0].NormalVaf, Is.EqualTo(0.0).Within(1e-10), "Uncovered normal yields VAF 0");
            Assert.That(calls[0].Status, Is.EqualTo(Status.Somatic), "Tumor-only present variant is somatic");
            Assert.That(calls[0].SomaticScore, Is.EqualTo(0.20).Within(1e-10), "score = 0.20 - 0.00");
        });
    }

    // M5 — Tumor threshold boundary: f_t exactly 0.05 is inclusive (present).
    // Evidence: DefaultTumorVafThreshold = 0.05.
    [Test]
    public void CallSomaticMutations_TumorVafAtThreshold_IsPresentAndSomatic()
    {
        var calls = OncologyAnalyzer.CallSomaticMutations(new[] { Make(5, 100, 0, 100) });

        Assert.That(calls[0].Status, Is.EqualTo(Status.Somatic),
            "f_t == 0.05 meets the inclusive presence threshold");
    }

    // M6 — Normal threshold boundary: f_n exactly 0.01 is inclusive (absent) → Somatic; score 0.30-0.01.
    // Evidence: DefaultNormalVafThreshold = 0.01.
    [Test]
    public void CallSomaticMutations_NormalVafAtThreshold_IsAbsentAndSomatic()
    {
        var calls = OncologyAnalyzer.CallSomaticMutations(new[] { Make(30, 100, 1, 100) });

        Assert.Multiple(() =>
        {
            Assert.That(calls[0].Status, Is.EqualTo(Status.Somatic), "f_n == 0.01 meets the inclusive absence ceiling");
            Assert.That(calls[0].SomaticScore, Is.EqualTo(0.29).Within(1e-10), "score = 0.30 - 0.01");
        });
    }

    // M7 — CHIP-like normal: f_n=0.03 > 0.01 → Germline.
    // Evidence: Mutect2 (Benjamin 2019) — clonal-hematopoiesis contamination present in normal.
    [Test]
    public void CallSomaticMutations_LowLevelNormalContamination_ClassifiesGermline()
    {
        var calls = OncologyAnalyzer.CallSomaticMutations(new[] { Make(30, 100, 3, 100) });

        Assert.That(calls[0].Status, Is.EqualTo(Status.Germline),
            "Normal VAF above 1% ceiling is treated as present in normal (germline/contamination)");
    }

    // M10 — Order and count preserved across a mixed panel.
    // Evidence: INV-6 implementation contract.
    [Test]
    public void CallSomaticMutations_MixedPanel_PreservesOrderAndCount()
    {
        var input = new[]
        {
            Make(25, 100, 0, 100),  // Somatic
            Make(48, 100, 50, 100), // Germline
            Make(2, 100, 0, 100),   // NotDetected
        };

        var calls = OncologyAnalyzer.CallSomaticMutations(input);

        Assert.Multiple(() =>
        {
            Assert.That(calls, Has.Count.EqualTo(3), "One call per input variant");
            Assert.That(calls[0].Status, Is.EqualTo(Status.Somatic), "Order preserved: first is somatic");
            Assert.That(calls[1].Status, Is.EqualTo(Status.Germline), "Order preserved: second is germline");
            Assert.That(calls[2].Status, Is.EqualTo(Status.NotDetected), "Order preserved: third not detected");
        });
    }

    // S1 — Normal just above threshold: f_n=0.02 → Germline.
    [Test]
    public void CallSomaticMutations_NormalVafJustAboveThreshold_ClassifiesGermline()
    {
        var calls = OncologyAnalyzer.CallSomaticMutations(new[] { Make(30, 100, 2, 100) });

        Assert.That(calls[0].Status, Is.EqualTo(Status.Germline), "f_n = 0.02 exceeds the 0.01 absence ceiling");
    }

    // S2 — Custom thresholds reclassify a sub-default variant as somatic.
    [Test]
    public void CallSomaticMutations_LowerTumorThreshold_ReclassifiesAsSomatic()
    {
        var variant = new[] { Make(3, 100, 0, 100) }; // f_t = 0.03

        var defaultCalls = OncologyAnalyzer.CallSomaticMutations(variant);
        var customCalls = OncologyAnalyzer.CallSomaticMutations(variant, tumorVafThreshold: 0.02);

        Assert.Multiple(() =>
        {
            Assert.That(defaultCalls[0].Status, Is.EqualTo(Status.NotDetected), "0.03 < default 0.05");
            Assert.That(customCalls[0].Status, Is.EqualTo(Status.Somatic), "0.03 ≥ custom 0.02 → somatic");
        });
    }

    // C1 — Empty input yields an empty result.
    [Test]
    public void CallSomaticMutations_EmptyInput_ReturnsEmpty()
    {
        var calls = OncologyAnalyzer.CallSomaticMutations(System.Array.Empty<VO>());

        Assert.That(calls, Is.Empty, "No variants in, no calls out");
    }

    [Test]
    public void CallSomaticMutations_NullInput_Throws()
    {
        Assert.Throws<System.ArgumentNullException>(
            () => OncologyAnalyzer.CallSomaticMutations(null!),
            "Null variant collection is rejected");
    }

    [Test]
    public void CallSomaticMutations_ThresholdOutOfRange_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<System.ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.CallSomaticMutations(System.Array.Empty<VO>(), tumorVafThreshold: 1.5),
                "Tumor threshold above 1 is rejected");
            Assert.Throws<System.ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.CallSomaticMutations(System.Array.Empty<VO>(), normalVafThreshold: -0.1),
                "Negative normal threshold is rejected");
        });
    }

    [Test]
    public void Classify_AltExceedsTotal_Throws()
    {
        Assert.Throws<System.ArgumentOutOfRangeException>(
            () => OncologyAnalyzer.Classify(Make(120, 100, 0, 100)),
            "Alt reads cannot exceed total reads");
    }

    // Read counts must be non-negative (contract §3.3); the negative-read guard is part of
    // this unit's classification path (CalculateVaf), not only the standalone CalculateVAF.
    [Test]
    public void Classify_NegativeReadCounts_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<System.ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.Classify(Make(-1, 100, 0, 100)),
                "Negative tumor alt reads are rejected");
            Assert.Throws<System.ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.Classify(Make(10, 100, -2, 100)),
                "Negative normal alt reads are rejected");
            Assert.Throws<System.ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.Classify(Make(10, -100, 0, 100)),
                "Negative tumor total reads are rejected");
        });
    }

    // Direct coverage of the public single-variant Classify overload: all three Stage-A branches.
    // f_t=0.25,f_n=0 → Somatic (Saunders 2012); f_t=0.48,f_n=0.50 → Germline (Benjamin 2019);
    // f_t=0.02<0.05 → NotDetected (Yan 2021). Threshold defaults τ_t=0.05, τ_n=0.01.
    [Test]
    public void Classify_SingleVariant_CoversAllThreeBranches()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.Classify(Make(25, 100, 0, 100)).Status,
                Is.EqualTo(Status.Somatic), "f_t=0.25 ≥ 0.05, f_n=0.00 ≤ 0.01 → Somatic");
            Assert.That(OncologyAnalyzer.Classify(Make(48, 100, 50, 100)).Status,
                Is.EqualTo(Status.Germline), "f_t=0.48, f_n=0.50 > 0.01 → Germline");
            Assert.That(OncologyAnalyzer.Classify(Make(2, 100, 0, 100)).Status,
                Is.EqualTo(Status.NotDetected), "f_t=0.02 < 0.05 → NotDetected");
        });
    }

    #endregion

    #region FilterGermlineVariants Tests

    // M8 — Filter returns exactly the somatic subset, in order.
    // Evidence: Mutect2 (Benjamin 2019) — calls somatic variants only.
    [Test]
    public void FilterGermlineVariants_MixedPanel_ReturnsOnlySomatic()
    {
        var input = new[]
        {
            Make(25, 100, 0, 100),  // Somatic
            Make(48, 100, 50, 100), // Germline (removed)
            Make(2, 100, 0, 100),   // NotDetected (removed)
            Make(40, 100, 0, 100),  // Somatic
        };

        var somatic = OncologyAnalyzer.FilterGermlineVariants(input);

        Assert.Multiple(() =>
        {
            Assert.That(somatic, Has.Count.EqualTo(2), "Only the two somatic variants remain");
            Assert.That(somatic.All(c => c.Status == Status.Somatic), Is.True, "Every retained call is somatic");
            Assert.That(somatic[0].TumorVaf, Is.EqualTo(0.25).Within(1e-10), "First somatic kept in order");
            Assert.That(somatic[1].TumorVaf, Is.EqualTo(0.40).Within(1e-10), "Second somatic kept in order");
        });
    }

    [Test]
    public void FilterGermlineVariants_NullInput_Throws()
    {
        Assert.Throws<System.ArgumentNullException>(
            () => OncologyAnalyzer.FilterGermlineVariants(null!),
            "Null variant collection is rejected");
    }

    #endregion

    #region CalculateSomaticScore Tests

    // M9 — Score = f_t − f_n = 0.25 − 0.05 = 0.20.
    // Evidence: INV-3 separation score (ASSUMPTION, documented).
    [Test]
    public void CalculateSomaticScore_SeparationBetweenTumorAndNormal_ReturnsDifference()
    {
        double score = OncologyAnalyzer.CalculateSomaticScore(Make(25, 100, 5, 100));

        Assert.That(score, Is.EqualTo(0.20).Within(1e-10), "score = 0.25 - 0.05 = 0.20");
    }

    // S3 — Score is 0 when the normal carries the allele at or above the tumor level.
    [Test]
    public void CalculateSomaticScore_NormalAtOrAboveTumor_ReturnsZero()
    {
        double score = OncologyAnalyzer.CalculateSomaticScore(Make(10, 100, 20, 100));

        Assert.That(score, Is.EqualTo(0.0).Within(1e-10), "No somatic separation when f_n ≥ f_t");
    }

    #endregion

    #region Mutect2 somatic likelihoods model (CallSomaticMutationsMutect2)

    // Reference values: a per-read Python port of GATK SomaticLikelihoodsEngine.logEvidence,
    // SomaticGenotypingEngine.somaticLogOdds / diploidAltLogOdds, PairHMM tri-state likelihoods (ε/3) and the
    // Q45 global-mismapping cap (broadinstitute/gatk master, fetched 2026-09-28). The variational TLOD was
    // also checked against the exact flat-prior marginal likelihood (numerical integration): e.g.
    // 25 alt / 75 ref at Q30: variational 61.5425 vs exact 61.5429 log10 units.
    private const double LodTolerance = 1e-8;

    [TestCase(75, 25, 30, 61.54246801643632)]
    [TestCase(52, 48, 30, 135.9216837925928)]
    [TestCase(98, 2, 30, 1.2661263748027127)]
    [TestCase(97, 3, 30, 3.2295883512710644)]
    [TestCase(97, 3, 20, 0.3263769386302512)]
    [TestCase(95, 5, 30, 7.515738706497197)]
    [TestCase(80, 20, 40, 66.80951519855469)]
    [TestCase(80, 20, 50, 67.26788516897696)] // Q50: mismatch likelihood floored by the Q45 mismapping cap
    [TestCase(0, 10, 30, 33.72555096640962)]
    [TestCase(100, 0, 30, -2.0042635241874462)]
    public void CalculateMutect2TumorLog10Odds_MatchesGatkReference(int refReads, int altReads, int q, double expected)
    {
        double tlod = OncologyAnalyzer.CalculateMutect2TumorLog10Odds(refReads, altReads, q);

        Assert.That(tlod, Is.EqualTo(expected).Within(LodTolerance),
            $"TLOD({refReads} ref, {altReads} alt, Q{q}) must equal the GATK somatic-likelihoods reference");
    }

    [TestCase(100, 0, 30, 30.088511009736504)]
    [TestCase(50, 50, 30, -143.74582613754575)]
    [TestCase(97, 3, 30, 19.658450780899575)]
    [TestCase(99, 1, 30, 26.61182426679086)]
    [TestCase(7, 0, 30, 2.106195770681557)]
    [TestCase(8, 0, 30, 2.407080880778922)]
    [TestCase(80, 20, 50, -59.89837377162566)]
    public void CalculateMutect2NormalLog10Odds_MatchesGatkReference(int refReads, int altReads, int q, double expected)
    {
        double nlod = OncologyAnalyzer.CalculateMutect2NormalLog10Odds(refReads, altReads, q);

        Assert.That(nlod, Is.EqualTo(expected).Within(LodTolerance),
            $"NLOD({refReads} ref, {altReads} alt, Q{q}) = log10 P(hom-ref)/P(het)");
    }

    [Test]
    public void CalculateMutect2LogOdds_EmptyPileup_IsZero()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.CalculateMutect2TumorLog10Odds(0, 0, 30), Is.EqualTo(0.0),
                "GATK: evidence 0 for both allele sets when there are no reads");
            Assert.That(OncologyAnalyzer.CalculateMutect2NormalLog10Odds(0, 0, 30), Is.EqualTo(0.0),
                "No normal reads: hom-ref and het equally likely");
        });
    }

    [Test]
    public void CallSomaticMutationsMutect2_ClassifiesByTlodAndNlod()
    {
        var input = new[]
        {
            Make(25, 100, 0, 100),  // TLOD 61.54 > 3, NLOD 30.09 > 2.2 → Somatic
            Make(48, 100, 50, 100), // TLOD 135.92 > 3, NLOD −143.75 ≤ 2.2 → Germline
            Make(2, 100, 0, 100),   // TLOD 1.27 ≤ 3 → NotDetected
            Make(30, 100, 3, 100),  // normal 3/100: NLOD 19.66 > 2.2 → Somatic (not a het germline)
        };

        var calls = OncologyAnalyzer.CallSomaticMutationsMutect2(input, baseQuality: 30);

        Assert.Multiple(() =>
        {
            Assert.That(calls, Has.Count.EqualTo(4), "One call per variant, in order");
            Assert.That(calls[0].Status, Is.EqualTo(Status.Somatic));
            Assert.That(calls[0].TumorLog10Odds, Is.EqualTo(61.54246801643632).Within(LodTolerance));
            Assert.That(calls[0].NormalLog10Odds, Is.EqualTo(30.088511009736504).Within(LodTolerance));
            Assert.That(calls[0].TumorVaf, Is.EqualTo(0.25).Within(1e-12));
            Assert.That(calls[1].Status, Is.EqualTo(Status.Germline));
            Assert.That(calls[2].Status, Is.EqualTo(Status.NotDetected));
            Assert.That(calls[3].Status, Is.EqualTo(Status.Somatic));
            Assert.That(calls[3].NormalLog10Odds, Is.EqualTo(19.658450780899575).Within(LodTolerance));
        });
    }

    // Base quality matters: 3/100 alt reads pass the TLOD 3.0 emission threshold at Q30 (3.23) but not at Q20 (0.33).
    [Test]
    public void CallSomaticMutationsMutect2_LowBaseQuality_RaisesDetectionBar()
    {
        var variant = new[] { Make(3, 100, 0, 100) };

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.CallSomaticMutationsMutect2(variant, 30)[0].Status, Is.EqualTo(Status.Somatic));
            Assert.That(OncologyAnalyzer.CallSomaticMutationsMutect2(variant, 20)[0].Status, Is.EqualTo(Status.NotDetected));
        });
    }

    // NLOD per hom-ref Q30 read = log10(2(1−ε)/(1−ε+ε/3)) ≈ 0.3009 ⇒ 7 reads 2.106 ≤ 2.2 (germline not excluded),
    // 8 reads 2.407 > 2.2 (somatic): Mutect2 needs normal depth to rule out a germline het.
    [Test]
    public void CallSomaticMutationsMutect2_NormalDepthRequiredToExcludeGermline()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.CallSomaticMutationsMutect2(new[] { Make(25, 100, 0, 7) }, 30)[0].Status,
                Is.EqualTo(Status.Germline), "7 normal ref reads: NLOD 2.106 ≤ 2.2");
            Assert.That(OncologyAnalyzer.CallSomaticMutationsMutect2(new[] { Make(25, 100, 0, 8) }, 30)[0].Status,
                Is.EqualTo(Status.Somatic), "8 normal ref reads: NLOD 2.407 > 2.2");
        });
    }

    // mutect.tex: "If we have no matched normal, ℓ_n = 1" — tumor-only mode skips the NLOD test. With a matched
    // normal of zero coverage NLOD = 0 ≤ 2.2 and Mutect2 skips the allele as possibly germline.
    [Test]
    public void CallSomaticMutationsMutect2_TumorOnlyVersusUncoveredNormal()
    {
        var variant = new[] { Make(20, 100, 0, 0) };

        var tumorOnly = OncologyAnalyzer.CallSomaticMutationsMutect2(variant, 30, hasMatchedNormal: false)[0];
        var uncovered = OncologyAnalyzer.CallSomaticMutationsMutect2(variant, 30, hasMatchedNormal: true)[0];

        Assert.Multiple(() =>
        {
            Assert.That(tumorOnly.Status, Is.EqualTo(Status.Somatic));
            Assert.That(double.IsNaN(tumorOnly.NormalLog10Odds), Is.True, "No NLOD without a matched normal");
            Assert.That(uncovered.NormalLog10Odds, Is.EqualTo(0.0));
            Assert.That(uncovered.Status, Is.EqualTo(Status.Germline));
        });
    }

    [Test]
    public void CallSomaticMutationsMutect2_InvalidInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<System.ArgumentNullException>(() => OncologyAnalyzer.CallSomaticMutationsMutect2(null!, 30));
            Assert.Throws<System.ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.CallSomaticMutationsMutect2(System.Array.Empty<VO>(), 0), "Q must be ≥ 1");
            Assert.Throws<System.ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.CallSomaticMutationsMutect2(System.Array.Empty<VO>(), 30, tumorLog10OddsThreshold: double.NaN));
            Assert.Throws<System.ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.CallSomaticMutationsMutect2(new[] { Make(120, 100, 0, 100) }, 30), "alt > total");
            Assert.Throws<System.ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.CalculateMutect2TumorLog10Odds(-1, 3, 30));
        });
    }

    #endregion

    #region Mutect2 per-read qualities and allele fraction

    // Reference values: per-read Python port of GATK PairHMMLikelihoodCalculationEngine.capMinimumReadQualities
    // (MAPQ cap, quality < 18 -> 6), PairHMM priors, the Q45 cap, SomaticLikelihoodsEngine and
    // SomaticGenotypingEngine (somaticLogOdds, diploidAltLogOdds, addGenotypes AF), scipy 1.18.1.
    private static OncologyAnalyzer.Mutect2Read[] Reads(params (int Quality, int Count)[] groups)
        => groups.SelectMany(g => Enumerable.Repeat(new OncologyAnalyzer.Mutect2Read(g.Quality), g.Count)).ToArray();

    private static OncologyAnalyzer.Mutect2Pileup PerReadPileup(string name) => name switch
    {
        "mixed" => new(Reads((37, 30), (30, 30), (22, 15)), Reads((35, 12), (20, 6), (41, 3))),
        "lowq" => new(Reads((37, 97)), Reads((12, 1), (17, 1), (5, 1))),
        "q18" => new(Reads((37, 97)), Reads((18, 3))),
        "mapq" => new(
            Enumerable.Repeat(new OncologyAnalyzer.Mutect2Read(37, 60), 40).ToArray(),
            Enumerable.Repeat(new OncologyAnalyzer.Mutect2Read(37, 60), 4)
                .Concat(Enumerable.Repeat(new OncologyAnalyzer.Mutect2Read(37, 10), 4)).ToArray()),
        "other" => new(Reads((30, 50)), Reads((30, 10)), Reads((30, 5))),
        "normal" => new(Reads((33, 20), (25, 10)), Reads((15, 1))),
        "altOnly" => new(Reads(), Reads((30, 1), (40, 1), (2, 1))),
        _ => throw new System.ArgumentException(name),
    };

    [TestCase("mixed", 53.218319030797026, -47.18980218685256, 0.22384949554496725)]
    [TestCase("lowq", -1.9412799265439824, 27.107616809762035, 0.011665599742952164)]
    [TestCase("q18", -0.21787240063019372, 23.282673001696253, 0.03498201703403422)]
    [TestCase("mapq", 11.059644196157194, -6.250077045012512, 0.1475565024096578)]
    [TestCase("other", 22.09527599702395, -16.713760823614532, 0.1768368720702863)]
    [TestCase("normal", -1.4339761335898193, 8.328361376509132, 0.03551442478429542)]
    [TestCase("altOnly", 8.311050246294672, -8.048360777574839, 0.7963524523758355)]
    public void Mutect2PerRead_MatchesGatkReference(string name, double tlod, double nlod, double alleleFraction)
    {
        var pileup = PerReadPileup(name);

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.CalculateMutect2TumorLog10Odds(pileup), Is.EqualTo(tlod).Within(LodTolerance));
            Assert.That(OncologyAnalyzer.CalculateMutect2NormalLog10Odds(pileup), Is.EqualTo(nlod).Within(LodTolerance));
            Assert.That(OncologyAnalyzer.CalculateMutect2AlleleFraction(pileup), Is.EqualTo(alleleFraction).Within(LodTolerance));
        });
    }

    // GATK --base-quality-score-threshold 6 keeps the qualities 12 and 17 (5 is still raised to 6).
    [Test]
    public void Mutect2PerRead_BaseQualityScoreThreshold_IsApplied()
    {
        var pileup = PerReadPileup("lowq");

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.CalculateMutect2TumorLog10Odds(pileup, 6),
                Is.EqualTo(-1.3958838576003676).Within(LodTolerance));
            Assert.That(OncologyAnalyzer.CalculateMutect2AlleleFraction(pileup, 6),
                Is.EqualTo(0.022943492579767053).Within(LodTolerance));
        });
    }

    [TestCase(75, 25, 30, 61.54246801643642, 0.25474322063862076)]
    [TestCase(97, 3, 30, 3.2295883512710333, 0.03895499089570391)]
    [TestCase(98, 2, 30, 1.2661263748027505, 0.029164555722487853)]
    [TestCase(100, 0, 30, -2.004263524187445, 0.009805850300185492)]
    [TestCase(0, 10, 30, 33.72555096640962, 0.9166517179319523)]
    [TestCase(48, 52, 30, 149.82843076437564, 0.5196206375091138)]
    [TestCase(97, 3, 10, -1.9091529686095603, 0.012866617182660193)] // Q10 < 18 is used as Q6
    [TestCase(20, 80, 20, 175.23131132740653, 0.796041182632117)]
    [TestCase(0, 0, 30, 0.0, 0.5)]                                   // flat prior only
    public void Mutect2CountForm_TlodAndAlleleFraction_MatchGatkReference(
        int refReads, int altReads, int q, double tlod, double alleleFraction)
    {
        var perRead = new OncologyAnalyzer.Mutect2Pileup(Reads((q, refReads)), Reads((q, altReads)));

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.CalculateMutect2TumorLog10Odds(refReads, altReads, q), Is.EqualTo(tlod).Within(LodTolerance));
            Assert.That(OncologyAnalyzer.CalculateMutect2TumorLog10Odds(perRead), Is.EqualTo(tlod).Within(LodTolerance));
            Assert.That(OncologyAnalyzer.CalculateMutect2AlleleFraction(refReads, altReads, q), Is.EqualTo(alleleFraction).Within(LodTolerance));
            Assert.That(OncologyAnalyzer.CalculateMutect2AlleleFraction(perRead), Is.EqualTo(alleleFraction).Within(LodTolerance));
        });
    }

    [Test]
    public void CallSomaticMutationsMutect2_PerRead_ReportsCountsFractionsAndStatus()
    {
        var sites = new[]
        {
            new OncologyAnalyzer.Mutect2ReadEvidence("chr1", 10, "A", "T", PerReadPileup("mixed"), PerReadPileup("normal")),
            new OncologyAnalyzer.Mutect2ReadEvidence("chr1", 20, "C", "G", PerReadPileup("other")),
            new OncologyAnalyzer.Mutect2ReadEvidence("chr1", 30, "C", "G", PerReadPileup("mixed"), PerReadPileup("other")),
            new OncologyAnalyzer.Mutect2ReadEvidence("chr1", 40, "C", "G", PerReadPileup("lowq"), PerReadPileup("normal")),
        };

        var calls = OncologyAnalyzer.CallSomaticMutationsMutect2(sites);

        Assert.Multiple(() =>
        {
            Assert.That(calls.Select(c => c.Status),
                Is.EqualTo(new[] { Status.Somatic, Status.Somatic, Status.Germline, Status.NotDetected }));
            Assert.That(calls[0].Variant, Is.EqualTo(new VO("chr1", 10, "A", "T", 21, 96, 1, 31)));
            Assert.That(calls[0].TumorVaf, Is.EqualTo(21.0 / 96.0));
            Assert.That(calls[0].TumorAlleleFraction, Is.EqualTo(0.22384949554496725).Within(LodTolerance));
            Assert.That(calls[0].NormalAlleleFraction, Is.EqualTo(0.03551442478429542).Within(LodTolerance));
            Assert.That(calls[1].Variant.TumorTotalReads, Is.EqualTo(65), "other-base reads count in depth");
            Assert.That(calls[1].NormalLog10Odds, Is.NaN, "no normal pileup: tumor-only");
            Assert.That(calls[1].NormalAlleleFraction, Is.NaN);
        });
    }

    [Test]
    public void CallSomaticMutationsMutect2_CountForm_ExposesAlleleFractions()
    {
        var variant = new[] { Make(25, 100, 0, 8) };

        var matched = OncologyAnalyzer.CallSomaticMutationsMutect2(variant, 30)[0];
        var tumorOnly = OncologyAnalyzer.CallSomaticMutationsMutect2(variant, 30, hasMatchedNormal: false)[0];

        Assert.Multiple(() =>
        {
            Assert.That(matched.TumorAlleleFraction, Is.EqualTo(0.25474322063862076).Within(LodTolerance));
            Assert.That(matched.NormalAlleleFraction, Is.EqualTo(0.1000177044348996).Within(LodTolerance));
            Assert.That(tumorOnly.NormalAlleleFraction, Is.NaN);
        });
    }

    [Test]
    public void CallSomaticMutationsMutect2_PerReadInvalidInput_Throws()
    {
        var good = PerReadPileup("q18");
        var badQuality = new OncologyAnalyzer.Mutect2Pileup(Reads(), new[] { new OncologyAnalyzer.Mutect2Read(-1) });
        var badMapq = new OncologyAnalyzer.Mutect2Pileup(Reads(), new[] { new OncologyAnalyzer.Mutect2Read(30, 256) });

        Assert.Multiple(() =>
        {
            Assert.Throws<System.ArgumentNullException>(
                () => OncologyAnalyzer.CalculateMutect2TumorLog10Odds((OncologyAnalyzer.Mutect2Pileup)null!));
            Assert.Throws<System.ArgumentNullException>(
                () => OncologyAnalyzer.CalculateMutect2AlleleFraction(new OncologyAnalyzer.Mutect2Pileup(null!, Reads())));
            Assert.Throws<System.ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateMutect2TumorLog10Odds(badQuality));
            Assert.Throws<System.ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateMutect2TumorLog10Odds(badMapq));
            Assert.Throws<System.ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.CalculateMutect2TumorLog10Odds(good, 5), "GATK requires the threshold >= 6");
            Assert.Throws<System.ArgumentNullException>(
                () => OncologyAnalyzer.CallSomaticMutationsMutect2(new OncologyAnalyzer.Mutect2ReadEvidence[] { null! }));
        });
    }

    #endregion

    #region Mutect2 read x allele likelihood matrix (multiallelic sites and indels)

    // Expected values: compiled GATK 4.6.1.0 classes (AlleleLikelihoods.normalizeLikelihoods,
    // SomaticGenotypingEngine.somaticLogOdds / diploidAltLogOdds / addGenotypes) run on the same matrices.

    private static readonly double Q30Match = System.Math.Log(1.0 - 0.001);
    private static readonly double Q30Mismatch = System.Math.Log(0.001 / 3.0);

    private static double[] Q30Row(int alleles, int supported)
        => Enumerable.Range(0, alleles).Select(a => a == supported ? Q30Match : Q30Mismatch).ToArray();

    private static IReadOnlyList<double>[] Matrix(params (int Count, double[] Row)[] groups)
        => groups.SelectMany(g => Enumerable.Repeat((IReadOnlyList<double>)g.Row, g.Count)).ToArray();

    private static OncologyAnalyzer.Mutect2LikelihoodSite Site(
        string[] alternates, IReadOnlyList<double>[] tumor, IReadOnlyList<double>[]? normal = null)
        => new("chr1", 100, "A", alternates, tumor, normal);

    private static OncologyAnalyzer.Mutect2LikelihoodSite IndelSite() => Site(
        new[] { "AT", "ATT" },
        Matrix(
            (30, new[] { -2.5, -14.0, -11.0 }),
            (8, new[] { -16.0, -3.1, -9.0 }),
            (5, new[] { -13.0, -10.5, -4.0 }),
            (3, new[] { -6.0, -6.4, -7.0 })));

    private static void AssertAllele(
        OncologyAnalyzer.Mutect2AlleleCall call, double tlod, double nlod, double nalod,
        double tumorFraction, double normalFraction, OncologyAnalyzer.SomaticStatus status)
    {
        Assert.Multiple(() =>
        {
            Assert.That(call.TumorLog10Odds, Is.EqualTo(tlod).Within(LodTolerance), call.AlternateAllele);
            Assert.That(call.NormalLog10Odds, Is.EqualTo(nlod).Within(LodTolerance), call.AlternateAllele);
            Assert.That(call.NormalArtifactLog10Odds, Is.EqualTo(nalod).Within(LodTolerance), call.AlternateAllele);
            Assert.That(call.TumorAlleleFraction, Is.EqualTo(tumorFraction).Within(LodTolerance), call.AlternateAllele);
            Assert.That(call.NormalAlleleFraction, Is.EqualTo(normalFraction).Within(LodTolerance), call.AlternateAllele);
            Assert.That(call.Status, Is.EqualTo(status), call.AlternateAllele);
        });
    }

    [Test]
    public void Mutect2Matrix_TwoSomaticAlts_MatchesGatk()
    {
        var site = Site(
            new[] { "C", "G" },
            Matrix((60, Q30Row(3, 0)), (25, Q30Row(3, 1)), (15, Q30Row(3, 2))),
            Matrix((30, Q30Row(3, 0))));

        var call = OncologyAnalyzer.CallSomaticMutationsMutect2(new[] { site })[0];

        AssertAllele(call.Alleles[0], 61.78380451057468, 9.026553302920957, -1.2040346776483226,
            0.2523476514289983, 0.03030861569395631, OncologyAnalyzer.SomaticStatus.Somatic);
        AssertAllele(call.Alleles[1], 33.020881648254964, 9.026553302920957, -1.2040346776483226,
            0.1551692379636898, 0.03030861569395631, OncologyAnalyzer.SomaticStatus.Somatic);
        Assert.Multiple(() =>
        {
            Assert.That(call.IsEmitted, Is.True);
            Assert.That(call.TumorReadCount, Is.EqualTo(100));
            Assert.That(call.NormalReadCount, Is.EqualTo(30));
            Assert.That(call.Alleles.Select(a => a.AlternateAllele), Is.EqualTo(new[] { "C", "G" }));
        });
    }

    [Test]
    public void Mutect2Matrix_GermlineSomaticAndUnsupportedAlleles_MatchGatk()
    {
        var site = Site(
            new[] { "C", "G", "T" },
            Matrix((40, Q30Row(4, 0)), (40, Q30Row(4, 1)), (12, Q30Row(4, 2))),
            Matrix((15, Q30Row(4, 0)), (15, Q30Row(4, 1))));

        var call = OncologyAnalyzer.CallSomaticMutationsMutect2(new[] { site })[0];

        AssertAllele(call.Alleles[0], 111.06745230952217, -43.1237478412637, 42.615363037589994,
            0.43167151586703684, 0.48484290160719756, OncologyAnalyzer.SomaticStatus.Germline);
        AssertAllele(call.Alleles[1], 25.612764648890398, 4.513276651460477, -1.0412268076498448,
            0.13665696826592574, 0.030314196785604923, OncologyAnalyzer.SomaticStatus.Somatic);
        // Not emitted: its fraction is over ref + emitted alts + itself.
        AssertAllele(call.Alleles[2], -1.5003055556537708, 4.513276651460477, -1.0412268076498448,
            0.010422395719038576, 0.02942243030482587, OncologyAnalyzer.SomaticStatus.NotDetected);
        Assert.That(call.IsEmitted, Is.True);
    }

    // Natural-log Pair-HMM-like likelihoods of an indel site, tumor-only; varying the two GATK options.
    [TestCase(0.0, 45, 16.019962212661174, 9.2015130080333, 0.19257268469502833, 0.12554833010686217)]
    [TestCase(0.01, 45, 15.978738586732742, 9.162222990830928, 0.19257268469502833, 0.12554833010686217)]
    [TestCase(0.0, 0, 16.107408802994513, 9.201430982567656, 0.19258734633125732, 0.12554833939039323)]
    [TestCase(0.0, 20, 6.578389121277874, 2.726903096093182, 0.21414211402208955, 0.11995901485914283)]
    public void Mutect2Matrix_IndelSiteTumorOnly_MatchesGatk(
        double minimumAlleleFraction, int mismappingRate, double tlod1, double tlod2, double af1, double af2)
    {
        var call = OncologyAnalyzer.CallSomaticMutationsMutect2(
            new[] { IndelSite() },
            minimumAlleleFraction: minimumAlleleFraction,
            globalReadMismappingRatePhred: mismappingRate)[0];

        Assert.Multiple(() =>
        {
            Assert.That(call.Alleles[0].TumorLog10Odds, Is.EqualTo(tlod1).Within(LodTolerance));
            Assert.That(call.Alleles[1].TumorLog10Odds, Is.EqualTo(tlod2).Within(LodTolerance));
            Assert.That(call.Alleles[0].TumorAlleleFraction, Is.EqualTo(af1).Within(LodTolerance));
            Assert.That(call.Alleles[1].TumorAlleleFraction, Is.EqualTo(af2).Within(LodTolerance));
            Assert.That(call.Alleles[0].NormalLog10Odds, Is.NaN);
            Assert.That(call.Alleles[0].NormalArtifactLog10Odds, Is.NaN);
            Assert.That(call.Alleles[0].NormalAlleleFraction, Is.NaN);
            Assert.That(call.Alleles[0].Status, Is.EqualTo(OncologyAnalyzer.SomaticStatus.Somatic));
            Assert.That(call.Alleles[1].Status, Is.EqualTo(tlod2 > 3.0
                ? OncologyAnalyzer.SomaticStatus.Somatic
                : OncologyAnalyzer.SomaticStatus.NotDetected));
        });
    }

    [Test]
    public void Mutect2Matrix_Biallelic_EqualsCountForm()
    {
        var site = Site(
            new[] { "T" },
            Matrix((97, Q30Row(2, 0)), (3, Q30Row(2, 1))),
            Matrix((8, Q30Row(2, 0))));

        var matrix = OncologyAnalyzer.CallSomaticMutationsMutect2(new[] { site })[0].Alleles[0];
        var counts = OncologyAnalyzer.CallSomaticMutationsMutect2(new[] { Make(3, 100, 0, 8) }, 30)[0];

        AssertAllele(matrix, counts.TumorLog10Odds, counts.NormalLog10Odds, matrix.NormalArtifactLog10Odds,
            counts.TumorAlleleFraction, counts.NormalAlleleFraction, counts.Status);
    }

    [Test]
    public void Mutect2Matrix_UncoveredSamples_GiveZeroOddsAndFlatFractions()
    {
        var empty = Matrix();
        var call = OncologyAnalyzer.CallSomaticMutationsMutect2(new[] { Site(new[] { "C", "G" }, empty, empty) })[0];

        AssertAllele(call.Alleles[0], 0.0, 0.0, 0.0, 0.5, 0.5, OncologyAnalyzer.SomaticStatus.NotDetected);
        Assert.That(call.IsEmitted, Is.False);
    }

    [Test]
    public void Mutect2Matrix_InvalidInput_Throws()
    {
        var good = Matrix((1, new[] { -1.0, -2.0 }));
        void Call(OncologyAnalyzer.Mutect2LikelihoodSite site, double minimumAlleleFraction = 0.0, int rate = 45)
            => OncologyAnalyzer.CallSomaticMutationsMutect2(
                new[] { site }, minimumAlleleFraction: minimumAlleleFraction, globalReadMismappingRatePhred: rate);

        Assert.Multiple(() =>
        {
            Assert.Throws<System.ArgumentNullException>(() => OncologyAnalyzer.CallSomaticMutationsMutect2(
                (IEnumerable<OncologyAnalyzer.Mutect2LikelihoodSite>)null!));
            Assert.Throws<System.ArgumentNullException>(() => Call(null!));
            Assert.Throws<System.ArgumentNullException>(() => Call(Site(new[] { "C" }, null!)));
            Assert.Throws<System.ArgumentException>(() => Call(Site(System.Array.Empty<string>(), good)));
            Assert.Throws<System.ArgumentException>(() => Call(Site(new[] { "C", "G" }, good)), "2 values, 3 alleles");
            Assert.Throws<System.ArgumentOutOfRangeException>(
                () => Call(Site(new[] { "C" }, Matrix((1, new[] { double.NaN, -1.0 })))));
            Assert.Throws<System.ArgumentOutOfRangeException>(
                () => Call(Site(new[] { "C" }, Matrix((1, new[] { double.PositiveInfinity, -1.0 })))));
            Assert.Throws<System.ArgumentOutOfRangeException>(
                () => Call(Site(new[] { "C" }, Matrix((1, new[] { double.NegativeInfinity, -1.0 }))), rate: 0));
            Assert.DoesNotThrow(
                () => Call(Site(new[] { "C" }, Matrix((1, new[] { double.NegativeInfinity, -1.0 })))),
                "the mismapping floor makes it finite");
            Assert.Throws<System.ArgumentOutOfRangeException>(() => Call(Site(new[] { "C" }, good), 1.0));
            Assert.Throws<System.ArgumentOutOfRangeException>(() => Call(Site(new[] { "C" }, good), -0.1));
        });
    }

    #endregion
}
