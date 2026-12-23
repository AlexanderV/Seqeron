// ONCO-ARTIFACT-001 — Sequencing Artifact Detection (OxoG / FFPE deamination / strand bias)
// Evidence: docs/Evidence/ONCO-ARTIFACT-001-Evidence.md
// TestSpec: tests/TestSpecs/ONCO-ARTIFACT-001.md
// Source: Chen L. et al. (2017). Science 355(6326):752-756. https://www.science.org/doi/10.1126/science.aai8690
//         Nature Methods (2017) 14:330 (GIV thresholds). https://www.nature.com/articles/nmeth.4254
//         Do H., Dobrovic A. (2015). FFPE deamination C:G>T:A. https://www.sciencedirect.com/science/article/pii/S152515781630188X
//         Damage-estimator, https://github.com/Ettwiller/Damage-estimator ; GATK 4.6.1.0 read-orientation model
//         GATK FilterMutectCalls ThresholdCalculator; gatk-docs hard filters (FS > 60, SOR > 3)
//         Broad GATK FisherStrand / StrandBiasTest. https://github.com/broadinstitute/gatk/blob/master/src/main/java/org/broadinstitute/hellbender/tools/walkers/annotator/StrandBiasTest.java

using Obs = Seqeron.Genomics.Oncology.OncologyAnalyzer.ArtifactObservation;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_FilterArtifacts_Tests
{
    // Balanced strand evidence shared by classification tests (strand bias is not the subject there).
    private static Obs Variant(char refBase, char altBase, int r1 = 0, int r2 = 0) =>
        new(refBase, altBase, RefForward: 10, RefReverse: 10, AltForward: 10, AltReverse: 10,
            AltReadsR1: r1, AltReadsR2: r2);

    private static readonly OncologyAnalyzer.ArtifactFilterOptions Screen =
        new() { Mode = OncologyAnalyzer.ArtifactDetectionMode.SubstitutionClassScreen };

    #region Default (evidence-based): substitution class is a label, not evidence

    // M1/M2 — a balanced C>T / G>A / G>T / C>A call (e.g. a true somatic variant) is not flagged: GATK has no
    // substitution-class filter (FilterMutectCalls uses the read-orientation posterior; hard filters use FS/SOR).
    [TestCase('C', 'T', OncologyAnalyzer.ArtifactType.FfpeDeamination)]
    [TestCase('G', 'A', OncologyAnalyzer.ArtifactType.FfpeDeamination)]
    [TestCase('G', 'T', OncologyAnalyzer.ArtifactType.OxoG)]
    [TestCase('C', 'A', OncologyAnalyzer.ArtifactType.OxoG)]
    public void ClassifyArtifact_Default_SubstitutionClassAloneNotFlagged(
        char refBase, char altBase, OncologyAnalyzer.ArtifactType type)
    {
        var call = OncologyAnalyzer.ClassifyArtifact(Variant(refBase, altBase, r1: 200, r2: 100));

        Assert.Multiple(() =>
        {
            Assert.That(call.Type, Is.EqualTo(type));
            Assert.That(call.IsArtifact, Is.False);
            Assert.That(call.ReadOrientationProbability, Is.Null, "no orientation data: no posterior, no flag");
            Assert.That((call.FailsStrandBiasFilter, call.FailsReadOrientationFilter), Is.EqualTo((false, false)));
        });
    }

    // GATK generic SNP hard filters (gatk-docs "Apply hard filters to a call set"): FS > 60.0, SOR > 3.0.
    // FS/SOR of these tables as computed by GATK 4.6.1.0: [10,10,8,0] 15.9988 / 4.4067 (SOR only),
    // [10,10,5,0] 12.128 / 3.611, [20,0,0,20] 108.38 / 6.089, [40,40,3,0] 6.16 / 2.833.
    [TestCase(10, 10, 8, 0, true)]
    [TestCase(10, 10, 5, 0, true)]
    [TestCase(20, 0, 0, 20, true)]
    [TestCase(40, 40, 3, 0, false)]
    [TestCase(10, 10, 10, 10, false)]
    public void ClassifyArtifact_Default_StrandBiasHardFilters(int refF, int refR, int altF, int altR, bool fails)
    {
        var call = OncologyAnalyzer.ClassifyArtifact(new Obs('A', 'G', refF, refR, altF, altR, 0, 0));

        Assert.Multiple(() =>
        {
            Assert.That(call.IsArtifact, Is.EqualTo(fails));
            Assert.That(call.FailsStrandBiasFilter, Is.EqualTo(fails));
            Assert.That(call.StrandOddsRatio,
                Is.EqualTo(OncologyAnalyzer.CalculateStrandOddsRatio(refF, refR, altF, altR)));
        });
    }

    [Test]
    public void ClassifyArtifact_Default_StrandBiasLimitsAreStrictAndConfigurable()
    {
        var variant = new Obs('A', 'G', 10, 10, 8, 0, 0, 0);
        var call = OncologyAnalyzer.ClassifyArtifact(variant);
        var atLimit = new OncologyAnalyzer.ArtifactFilterOptions
        {
            MaxFisherStrand = call.StrandBiasPhred,
            MaxStrandOddsRatio = call.StrandOddsRatio
        };

        Assert.Multiple(() =>
        {
            Assert.That((OncologyAnalyzer.SnvMaxFisherStrand, OncologyAnalyzer.SnvMaxStrandOddsRatio),
                Is.EqualTo((60.0, 3.0)));
            Assert.That(OncologyAnalyzer.ClassifyArtifact(variant, atLimit).IsArtifact, Is.False, "filter is '>'");
            Assert.That(OncologyAnalyzer.ClassifyArtifact(variant, atLimit with { MaxFisherStrand = 15 }).IsArtifact,
                Is.True);
        });
    }

    // Orientation evidence; posteriors are those of GATK 4.6.1.0 for the priors learned below
    // (see CalculateReadOrientationArtifactProbability_MatchesGatk).
    private static Obs Oriented(string context, char alt, int refF1R2, int refF2R1, int altF1R2, int altF2R1) =>
        new(context[1], alt, 10, 10, 6, 6, 0, 0)
        {
            Orientation = new OncologyAnalyzer.ReadOrientationSite(context, alt, refF1R2, refF2R1, altF1R2, altF2R1)
        };

    private static OncologyAnalyzer.ArtifactFilterOptions WithPriors() =>
        new() { ReadOrientationPriors = LearnReferencePriors() };

    private static readonly Obs OxoArtifact = Oriented("CCG", 'A', 20, 22, 0, 12);   // p = 0.99945527
    private static readonly Obs OxoSomatic = Oriented("CCG", 'A', 20, 22, 6, 6);     // p = 8.7854e-6
    private static readonly Obs FfpeArtifact = Oriented("ACG", 'T', 25, 27, 6, 0);   // p = 0.99484744

    [Test]
    public void ClassifyArtifact_Default_ReadOrientationPosteriorDecides()
    {
        var artifact = OncologyAnalyzer.ClassifyArtifact(OxoArtifact, WithPriors());
        var somatic = OncologyAnalyzer.ClassifyArtifact(OxoSomatic, WithPriors());
        var ffpe = OncologyAnalyzer.ClassifyArtifact(FfpeArtifact, WithPriors());

        Assert.Multiple(() =>
        {
            Assert.That(artifact.ReadOrientationProbability, Is.EqualTo(0.9994552710875153).Within(1e-8));
            Assert.That((artifact.IsArtifact, artifact.FailsReadOrientationFilter, artifact.FailsStrandBiasFilter),
                Is.EqualTo((true, true, false)));
            Assert.That(somatic.ReadOrientationProbability, Is.EqualTo(8.785444774882824E-6).Within(1e-13));
            Assert.That(somatic.IsArtifact, Is.False, "same class C>A, both orientations: kept");
            Assert.That(ffpe.Type, Is.EqualTo(OncologyAnalyzer.ArtifactType.FfpeDeamination));
            Assert.That(ffpe.IsArtifact, Is.True);
        });
    }

    [Test]
    public void ClassifyArtifact_Default_MissingOrientationInputs_NoPosteriorNoFlag()
    {
        var noAltCounts = Oriented("CCG", 'A', 20, 22, 0, 0);
        var unknownContext = OxoArtifact with
        {
            Orientation = OxoArtifact.Orientation!.Value with { ReferenceContext = "NCG" }
        };
        var emptyPriors = new OncologyAnalyzer.ArtifactFilterOptions
        {
            ReadOrientationPriors = new Dictionary<string, OncologyAnalyzer.ReadOrientationPrior>()
        };

        Assert.Multiple(() =>
        {
            foreach (var call in new[]
            {
                OncologyAnalyzer.ClassifyArtifact(OxoArtifact),                     // no priors
                OncologyAnalyzer.ClassifyArtifact(OxoArtifact, emptyPriors),        // context not in the table
                OncologyAnalyzer.ClassifyArtifact(unknownContext, WithPriors()),    // N context
                OncologyAnalyzer.ClassifyArtifact(noAltCounts, WithPriors()),       // no alternate reads
                OncologyAnalyzer.ClassifyArtifact(OxoArtifact with { Orientation = null }, WithPriors()),
            })
            {
                Assert.That(call.ReadOrientationProbability, Is.Null);
                Assert.That(call.IsArtifact, Is.False);
            }
        });
    }

    [Test]
    public void ClassifyArtifact_InvalidOrientationOrOptions_Throws()
    {
        var wrongRef = OxoArtifact with { ReferenceAllele = 'G' };
        var wrongAlt = OxoArtifact with { AlternateAllele = 'T' };

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.ClassifyArtifact(wrongRef, WithPriors()));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.ClassifyArtifact(wrongAlt));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.ClassifyArtifact(OxoArtifact, null!));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.FilterArtifacts([], null!));
            foreach (var bad in new[]
            {
                new OncologyAnalyzer.ArtifactFilterOptions { ArtifactProbabilityThreshold = 1.1 },
                new OncologyAnalyzer.ArtifactFilterOptions { ArtifactProbabilityThreshold = double.NaN },
                new OncologyAnalyzer.ArtifactFilterOptions { MaxFisherStrand = -1 },
                new OncologyAnalyzer.ArtifactFilterOptions { MaxStrandOddsRatio = double.NaN },
                new OncologyAnalyzer.ArtifactFilterOptions { Mode = (OncologyAnalyzer.ArtifactDetectionMode)9 },
            })
            {
                Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.FilterArtifacts([], bad));
            }
        });
    }

    // Set threshold = GATK optimal F-score of the posteriors (here the somatic call's 8.8e-6); a set made of one
    // probable artifact gets threshold 1 (as FilterMutectCalls), whereas a single call uses 0.1.
    [Test]
    public void FilterArtifacts_Default_LearnsOrientationThresholdFromTheSet()
    {
        var somaticCt = Variant('C', 'T');
        var variants = new[] { OxoArtifact, somaticCt, OxoSomatic };

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.FilterArtifacts(variants, WithPriors()),
                Is.EqualTo(new[] { somaticCt, OxoSomatic }));
            Assert.That(OncologyAnalyzer.DetectOxoGArtifacts(variants, WithPriors()), Has.Count.EqualTo(1));
            Assert.That(OncologyAnalyzer.FilterArtifacts([OxoArtifact], WithPriors()), Has.Count.EqualTo(1));
            Assert.That(OncologyAnalyzer.ClassifyArtifact(OxoArtifact, WithPriors()).IsArtifact, Is.True);
            Assert.That(OncologyAnalyzer.DefaultArtifactProbabilityThreshold, Is.EqualTo(0.1));
            Assert.That(OncologyAnalyzer.FilterArtifacts(
                [OxoArtifact], WithPriors() with { ArtifactProbabilityThreshold = 0.5 }), Is.Empty);
            Assert.That(OncologyAnalyzer.FilterArtifacts(
                variants, WithPriors() with { ArtifactProbabilityThreshold = 1.0 }), Is.EqualTo(variants),
                "threshold is clamped to 1 - 1e-10");
        });
    }

    // Expected: ThresholdCalculator.calculateThresholdBasedOnOptimalFScore of gatk-package-4.6.1.0-local.jar.
    [TestCase(new double[0], 1.0, 0.0)]
    [TestCase(new[] { 0.999 }, 1.0, 1.0)]
    [TestCase(new[] { 0.0, 1.0 }, 1.0, 0.0)]
    [TestCase(new[] { 0.9, 0.95, 0.99 }, 1.0, 0.9)]
    [TestCase(new[] { 0.95, 0.0, 0.3, 0.7, 0.4, 0.0, 0.6 }, 1.0, 0.4)]
    [TestCase(new[] { 0.95, 0.0, 0.3, 0.7, 0.4, 0.0, 0.6 }, 0.5, 0.3)]
    [TestCase(new[] { 0.95, 0.0, 0.3, 0.7, 0.4, 0.0, 0.6 }, 2.0, 0.7)]
    [TestCase(new[] { 0.2, 0.5, 0.8 }, 0.5, 0.2)]
    [TestCase(new[] { 0.2, 0.5, 0.8 }, 2.0, 1.0)]
    public void CalculateOptimalFScoreThreshold_MatchesGatk(double[] probabilities, double beta, double expected)
        => Assert.That(OncologyAnalyzer.CalculateOptimalFScoreThreshold(probabilities, beta), Is.EqualTo(expected));

    [Test]
    public void CalculateOptimalFScoreThreshold_InvalidInput_Throws()
        => Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.CalculateOptimalFScoreThreshold(null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateOptimalFScoreThreshold([1.5]));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => OncologyAnalyzer.CalculateOptimalFScoreThreshold([0.5], -1));
        });

    #endregion

    #region Opt-in substitution-class screen

    // M1 — FFPE cytosine deamination: C>T (Do & Dobrovic 2015, C:G>T:A).
    [Test]
    public void ClassifyArtifact_Screen_CtoT_ClassifiesAsFfpeDeamination()
    {
        var call = OncologyAnalyzer.ClassifyArtifact(Variant('C', 'T'), Screen);

        Assert.Multiple(() =>
        {
            Assert.That(call.Type, Is.EqualTo(OncologyAnalyzer.ArtifactType.FfpeDeamination),
                "C>T is the canonical FFPE cytosine-deamination substitution (uracil pairs with adenine).");
            Assert.That(call.IsArtifact, Is.True, "FFPE deamination is flagged by substitution class alone.");
        });
    }

    // M2 — FFPE deamination on the antisense strand: G>A (Do & Dobrovic 2015).
    [Test]
    public void ClassifyArtifact_Screen_GtoA_ClassifiesAsFfpeDeamination()
    {
        var call = OncologyAnalyzer.ClassifyArtifact(Variant('G', 'A'), Screen);

        Assert.That(call.Type, Is.EqualTo(OncologyAnalyzer.ArtifactType.FfpeDeamination),
            "G>A is the antisense-strand read-out of C>T deamination (C:G>T:A).");
    }

    // M3 — OxoG oxidation: G>T (Chen 2017, G>T excess in read 1).
    [Test]
    public void ClassifyArtifact_Screen_GtoT_ClassifiesAsOxoG()
    {
        // GIV = 200/100 = 2.0 > 1.5 (damaged), so the OxoG class is confirmed and flagged.
        var call = OncologyAnalyzer.ClassifyArtifact(Variant('G', 'T', r1: 200, r2: 100), Screen);

        Assert.Multiple(() =>
        {
            Assert.That(call.Type, Is.EqualTo(OncologyAnalyzer.ArtifactType.OxoG),
                "G>T is the canonical 8-oxoguanine oxidation substitution.");
            Assert.That(call.IsArtifact, Is.True, "OxoG with GIV 2.0 (> 1.5) is a damaged-library artifact.");
        });
    }

    // M4 — OxoG oxidation reverse complement: C>A (Chen 2017, C>A excess in read 2).
    [Test]
    public void ClassifyArtifact_Screen_CtoA_ClassifiesAsOxoG()
    {
        var call = OncologyAnalyzer.ClassifyArtifact(Variant('C', 'A', r1: 200, r2: 100), Screen);

        Assert.That(call.Type, Is.EqualTo(OncologyAnalyzer.ArtifactType.OxoG),
            "C>A is the reverse complement of G>T, the read-2 read-out of OxoG.");
    }

    // M5 — A>G is neither deamination nor oxidation (the artifact classes are substitution-specific).
    [Test]
    public void ClassifyArtifact_Screen_AtoG_ClassifiesAsNoneAndNotArtifact()
    {
        var call = OncologyAnalyzer.ClassifyArtifact(Variant('A', 'G', r1: 200, r2: 100), Screen);

        Assert.Multiple(() =>
        {
            Assert.That(call.Type, Is.EqualTo(OncologyAnalyzer.ArtifactType.None),
                "A>G is outside both artifact classes {C>T,G>A} and {G>T,C>A}.");
            Assert.That(call.IsArtifact, Is.False, "A non-artifact substitution is never flagged.");
        });
    }

    // M5 (extension) — OxoG class but undamaged GIV (≤ 1.5) is NOT flagged: class alone is insufficient.
    [Test]
    public void ClassifyArtifact_Screen_GtoT_LowGiv_NotFlaggedAsArtifact()
    {
        // GIV = 100/100 = 1.0 (undamaged): OxoG class present but no read-orientation imbalance.
        var call = OncologyAnalyzer.ClassifyArtifact(Variant('G', 'T', r1: 100, r2: 100), Screen);

        Assert.Multiple(() =>
        {
            Assert.That(call.Type, Is.EqualTo(OncologyAnalyzer.ArtifactType.OxoG), "Still the OxoG substitution class.");
            Assert.That(call.GivScore, Is.EqualTo(1.0).Within(1e-10), "GIV = 100/100 = 1.0 (undamaged).");
            Assert.That(call.IsArtifact, Is.False, "OxoG below the 1.5 GIV threshold is not a damaged-library artifact.");
        });
    }

    // INV-04 — disjoint classes (lowercase input also accepted; classification is case-insensitive).
    [Test]
    public void ClassifyArtifact_LowercaseBases_ClassifiesSameAsUppercase()
    {
        var call = OncologyAnalyzer.ClassifyArtifact(Variant('c', 't'), Screen);

        Assert.That(call.Type, Is.EqualTo(OncologyAnalyzer.ArtifactType.FfpeDeamination),
            "Base classification must be case-insensitive (c>t == C>T).");
    }

    #endregion

    #region CalculateGivScore

    // M6 — GIV = R1/R2 = 200/100 = 2.0, above the 1.5 damaged threshold (Chen 2017 / Nature Methods).
    [Test]
    public void CalculateGivScore_R1TwiceR2_ReturnsTwoAndExceedsDamagedThreshold()
    {
        double giv = OncologyAnalyzer.CalculateGivScore(200, 100);

        Assert.Multiple(() =>
        {
            Assert.That(giv, Is.EqualTo(2.0).Within(1e-10), "GIV = read1/read2 = 200/100 = 2.0.");
            Assert.That(giv, Is.GreaterThan(OncologyAnalyzer.DamagedGivThreshold),
                "GIV 2.0 exceeds the documented damaged threshold of 1.5.");
        });
    }

    // M7 — GIV = R1/R2 = 100/100 = 1.0 (undamaged; balanced read 1 and read 2).
    [Test]
    public void CalculateGivScore_BalancedReads_ReturnsOne()
    {
        double giv = OncologyAnalyzer.CalculateGivScore(100, 100);

        Assert.That(giv, Is.EqualTo(OncologyAnalyzer.UndamagedGivScore).Within(1e-10),
            "Balanced read1 = read2 gives GIV = 1.0, the undamaged baseline (Chen 2017).");
    }

    // C2 — GIV is directional: R1 < R2 gives GIV < 1 (no OxoG imbalance on this strand orientation).
    [Test]
    public void CalculateGivScore_R1HalfR2_ReturnsHalf()
    {
        double giv = OncologyAnalyzer.CalculateGivScore(100, 200);

        Assert.That(giv, Is.EqualTo(0.5).Within(1e-10),
            "GIV = 100/200 = 0.5 (< 1): the imbalance favours read 2, not the OxoG (read-1) direction.");
    }

    // S1 — read-2 count zero with read-1 support: maximal one-sided imbalance, no exception.
    [Test]
    public void CalculateGivScore_ZeroR2_ReturnsPositiveInfinity()
    {
        double giv = OncologyAnalyzer.CalculateGivScore(50, 0);

        Assert.That(double.IsPositiveInfinity(giv), Is.True,
            "All alt reads in read 1 and none in read 2 is a maximal imbalance (GIV = +inf).");
    }

    // S2 — both counts zero: no imbalance evidence, GIV defined as 1.0 (not NaN/exception).
    [Test]
    public void CalculateGivScore_BothZero_ReturnsOne()
    {
        double giv = OncologyAnalyzer.CalculateGivScore(0, 0);

        Assert.That(giv, Is.EqualTo(1.0).Within(1e-10),
            "No alt reads in either mate means no imbalance evidence: GIV = 1.0 (undamaged).");
    }

    [Test]
    public void CalculateGivScore_NegativeR1_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateGivScore(-1, 10),
            "Negative read counts are invalid.");
    }

    // Negative read-2 count is rejected too (mirror branch of the read-1 validation).
    [Test]
    public void CalculateGivScore_NegativeR2_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateGivScore(10, -1),
            "Negative read-2 count is invalid.");
    }

    #endregion

    #region CalculateStrandBias (FisherStrand FS)

    // M8 — Balanced table [10,10,10,10]: two-sided Fisher p = 1 => FS = -10*log10(1) = 0 (GATK).
    [Test]
    public void CalculateStrandBias_BalancedTable_ReturnsZero()
    {
        double fs = OncologyAnalyzer.CalculateStrandBias(10, 10, 10, 10);

        Assert.That(fs, Is.EqualTo(0.0).Within(1e-9),
            "A perfectly balanced strand table has Fisher p = 1, so FS = -10*log10(1) = 0.");
    }

    // M9 — Fully segregated table [20,0,0,20]: exact two-sided Fisher p = 1.4508889103849754e-11,
    // so FS = -10*log10(p) = 108.38365838736458. The expected p/FS were derived independently from the
    // hypergeometric two-sided Fisher formula (not from this implementation's output).
    [Test]
    public void CalculateStrandBias_FullySegregatedTable_ReturnsExactPhredScore()
    {
        double fs = OncologyAnalyzer.CalculateStrandBias(20, 0, 0, 20);

        Assert.That(fs, Is.EqualTo(108.38365838736458).Within(1e-6),
            "Independently computed: two-sided Fisher p = 1.4508889e-11 -> FS = -10*log10(p) = 108.3836584.");
    }

    // M9 (extension) — Partially biased table [15,5,5,15]: exact p = 0.0038475273083775634,
    // FS = 24.148182890180962 (independently derived from the hypergeometric formula).
    [Test]
    public void CalculateStrandBias_PartiallyBiasedTable_ReturnsExactPhredScore()
    {
        double fs = OncologyAnalyzer.CalculateStrandBias(15, 5, 5, 15);

        Assert.That(fs, Is.EqualTo(24.148182890180962).Within(1e-6),
            "Independently computed: two-sided Fisher p = 0.0038475273 -> FS = 24.1481829.");
    }

    // Edge case — an all-zero strand table (no reads at all) provides no evidence of strand bias:
    // p = 1 => FS = 0. Documented in the spec (§3.3: "An all-zero strand table yields p = 1, FS = 0").
    [Test]
    public void CalculateStrandBias_EmptyTable_ReturnsZero()
    {
        double fs = OncologyAnalyzer.CalculateStrandBias(0, 0, 0, 0);

        Assert.That(fs, Is.EqualTo(0.0).Within(1e-9),
            "A table with no reads has no evidence of strand bias: two-sided Fisher p = 1, FS = 0.");
    }

    // Edge case — a zero-margin table (no reverse reads at all): the two-sided Fisher p = 1 (no bias),
    // so FS = 0. Independently confirmed with scipy.stats.fisher_exact([[10,0],[10,0]]) = 1.0.
    [Test]
    public void CalculateStrandBias_ZeroMarginTable_ReturnsZero()
    {
        double fs = OncologyAnalyzer.CalculateStrandBias(10, 0, 10, 0);

        Assert.That(fs, Is.EqualTo(0.0).Within(1e-9),
            "All reads on the forward strand for both alleles gives no strand bias: p = 1, FS = 0.");
    }

    // C1 / INV-05 — monotonicity: increasing strand segregation does not decrease FS.
    [Test]
    public void CalculateStrandBias_IncreasingSegregation_FsIsNonDecreasing()
    {
        double balanced = OncologyAnalyzer.CalculateStrandBias(10, 10, 10, 10);
        double partial = OncologyAnalyzer.CalculateStrandBias(15, 5, 5, 15);
        double full = OncologyAnalyzer.CalculateStrandBias(20, 0, 0, 20);

        Assert.Multiple(() =>
        {
            Assert.That(partial, Is.GreaterThanOrEqualTo(balanced),
                "More strand segregation cannot lower the strand-bias score (Fisher p decreases).");
            Assert.That(full, Is.GreaterThan(partial),
                "A fully segregated table is more extreme than a partially biased one.");
        });
    }

    // S5 — negative strand count is invalid.
    [Test]
    public void CalculateStrandBias_NegativeCount_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateStrandBias(-1, 10, 10, 10),
            "Negative strand read counts are invalid.");
    }

    #endregion

    #region DetectOxoGArtifacts

    // M10 — only the OxoG-class variant with GIV > 1.5 is returned.
    [Test]
    public void DetectOxoGArtifacts_Screen_MixedVariants_ReturnsOnlyDamagedOxoG()
    {
        var variants = new[]
        {
            Variant('G', 'T', r1: 200, r2: 100), // OxoG, GIV 2.0 -> detected
            Variant('C', 'T', r1: 200, r2: 100), // FFPE deamination -> not OxoG
            Variant('G', 'T', r1: 100, r2: 100), // OxoG class but GIV 1.0 -> not damaged
            Variant('A', 'G', r1: 200, r2: 100), // non-artifact
        };

        var oxoG = OncologyAnalyzer.DetectOxoGArtifacts(variants, Screen);

        Assert.Multiple(() =>
        {
            Assert.That(oxoG, Has.Count.EqualTo(1), "Only one variant is a damaged OxoG artifact.");
            Assert.That(oxoG[0].Type, Is.EqualTo(OncologyAnalyzer.ArtifactType.OxoG), "The returned call is OxoG.");
            Assert.That(oxoG[0].GivScore, Is.EqualTo(2.0).Within(1e-10), "Its GIV is 2.0 (> 1.5).");
        });
    }

    // Empty variant set yields an empty OxoG result (nothing to detect).
    [Test]
    public void DetectOxoGArtifacts_Empty_ReturnsEmpty()
    {
        var oxoG = OncologyAnalyzer.DetectOxoGArtifacts(System.Array.Empty<Obs>());

        Assert.That(oxoG, Is.Empty, "An empty variant set produces no OxoG calls.");
    }

    [Test]
    public void DetectOxoGArtifacts_Null_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.DetectOxoGArtifacts(null!));
    }

    #endregion

    #region FilterArtifacts

    // M11 / INV-01 — artifacts removed, real variant kept; result is a subset in input order.
    [Test]
    public void FilterArtifacts_Screen_RemovesArtifactsKeepsRealVariant()
    {
        var real = Variant('A', 'G', r1: 50, r2: 50);       // non-artifact, must survive
        var variants = new[]
        {
            Variant('C', 'T', r1: 30, r2: 30),               // FFPE deamination -> removed
            real,                                            // kept
            Variant('G', 'T', r1: 200, r2: 100),             // OxoG GIV 2.0 -> removed
        };

        var kept = OncologyAnalyzer.FilterArtifacts(variants, Screen);

        Assert.Multiple(() =>
        {
            Assert.That(kept, Has.Count.EqualTo(1), "Both artifacts (FFPE C>T and damaged OxoG G>T) are removed.");
            Assert.That(kept[0], Is.EqualTo(real), "The surviving variant is the non-artifact A>G.");
            Assert.That(kept.All(v => variants.Contains(v)), Is.True, "INV-01: result is a subset of the input.");
        });
    }

    // M11 (default) — the same candidates carry no strand bias and no orientation data: nothing is removed.
    [Test]
    public void FilterArtifacts_Default_KeepsClassOnlyCandidates()
    {
        var variants = new[]
        {
            Variant('C', 'T', r1: 30, r2: 30),
            Variant('A', 'G', r1: 50, r2: 50),
            Variant('G', 'T', r1: 200, r2: 100),
        };

        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.FilterArtifacts(variants), Is.EqualTo(variants));
            Assert.That(OncologyAnalyzer.DetectOxoGArtifacts(variants), Is.Empty);
        });
    }

    // FilterArtifacts keeps an OxoG-class variant whose GIV is undamaged (≤ 1.5).
    [Test]
    public void FilterArtifacts_Screen_KeepsOxoGClassVariantWithUndamagedGiv()
    {
        var variants = new[] { Variant('G', 'T', r1: 100, r2: 100) }; // OxoG class, GIV 1.0 (undamaged)

        var kept = OncologyAnalyzer.FilterArtifacts(variants, Screen);

        Assert.That(kept, Has.Count.EqualTo(1),
            "An OxoG-class substitution without read-orientation imbalance is not filtered as an artifact.");
    }

    // S4 — empty input yields empty output.
    [Test]
    public void FilterArtifacts_Empty_ReturnsEmpty()
    {
        var kept = OncologyAnalyzer.FilterArtifacts(System.Array.Empty<Obs>());

        Assert.That(kept, Is.Empty, "Filtering an empty variant set returns an empty set.");
    }

    // S3 — null input throws.
    [Test]
    public void FilterArtifacts_Null_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.FilterArtifacts(null!));
    }

    #endregion

    #region FisherStrand / StrandOddsRatio vs GATK 4.6.1.0

    // Expected values: FisherStrand.pValueForContingencyTable and StrandOddsRatio.calculateSOR run from
    // gatk-package-4.6.1.0-local.jar. Tables with more than 400 reads are normalised by GATK before the test;
    // [1450,345,160,212] is the worked example of the StrandOddsRatio documentation (FS=48.628, SOR=0.592).
    [TestCase(10, 10, 10, 10, 0.0, 0.6931471805599453)]
    [TestCase(20, 0, 0, 20, 108.38365838736459, 6.089050017324094)]
    [TestCase(3000, 3100, 200, 20, 15.382959861543439, 4.527735959361602)]
    [TestCase(500, 500, 60, 2, 30.613445590464195, 6.026938935301642)]
    [TestCase(1450, 345, 160, 212, 48.62830275514996, 0.5917460788454016)]
    [TestCase(250, 251, 13, 1, 12.236026135581735, 3.9118645776611913)]
    [TestCase(5000, 4000, 30, 0, 0.0, 6.4234117117128395)]
    [TestCase(401, 0, 0, 0, 0.0, 6.1879464992031785E-6)]
    public void CalculateStrandBiasAndOddsRatio_MatchGatk(int refF, int refR, int altF, int altR, double fs, double sor)
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.CalculateStrandBias(refF, refR, altF, altR), Is.EqualTo(fs).Within(1e-8));
            Assert.That(OncologyAnalyzer.CalculateStrandOddsRatio(refF, refR, altF, altR), Is.EqualTo(sor).Within(1e-9));
        });
    }

    [Test]
    public void CalculateStrandOddsRatio_NegativeCount_Throws()
        => Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CalculateStrandOddsRatio(1, 1, 1, -1));

    // The GATK tie rule (FisherExactTest REL_ERR) shares the R/SciPy core; on tables without near-ties both rules
    // give scipy.stats.fisher_exact 1.18.
    [TestCase(3, 1, 1, 3, 0.48571428571428565)]
    [TestCase(10, 2, 3, 15, 0.0005367241191434357)]
    [TestCase(1000, 900, 30, 70, 1.2333751773876754e-05)]
    [TestCase(7, 0, 0, 9, 8.741258741258743e-05)]
    public void FisherExactTwoSidedPValue_BothTieRules_MatchScipy(int a, int b, int c, int d, double expected)
        => Assert.Multiple(() =>
        {
            Assert.That(StatisticsHelper.FisherExactTwoSidedPValue(a, b, c, d),
                Is.EqualTo(expected).Within(expected * 1e-9));
            Assert.That(StatisticsHelper.FisherExactTwoSidedPValue(a, b, c, d, static observed => observed * (1 - 10e-7)),
                Is.EqualTo(expected).Within(expected * 1e-9));
        });

    [Test]
    public void FisherExactTwoSidedPValue_WithTieRule_SingleTableNegativeCellOrNullRule()
    {
        Assert.Multiple(() =>
        {
            Assert.That(StatisticsHelper.FisherExactTwoSidedPValue(10, 0, 10, 0, static o => o), Is.EqualTo(1.0));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => StatisticsHelper.FisherExactTwoSidedPValue(-1, 0, 0, 0, static o => o));
            Assert.Throws<ArgumentNullException>(
                () => StatisticsHelper.FisherExactTwoSidedPValue(1, 1, 1, 1, null!));
        });
    }

    #endregion

    #region EstimateDamage (Damage-estimator GIV)

    // Synthetic samtools mpileups (-O -s); the expected rows were printed by Ettwiller/Damage-estimator
    // estimate_damage.pl (perl) on exactly these lines.
    private static readonly string[] Read1Pileup =
    {
        "chr1\t1\tg\t14\t^-.A.^5.^]....At^5.t.$T$\t??I@@?555?D@?@\tIIIIIIIIIIIIII\t77,67,11,4,50,7,73,40,18,58,28,3,28,50",
        "chr1\t2\tg\t18\t.t.^],$.t^I,...t.$.$^A,..T.\tDDI5?II5?@I5@@@DDD\tIIIIIIIIIIIIIIIIII\t17,24,26,54,95,63,79,9,37,18,75,3,41,95,46,4,49,94",
        "chr1\t3\tg\t22\t^.t.,.,t^+...T$C..tT,ct,aTt$\tD55???5DIII@5@II?5?5@@\tIIIIIIIIIIIIIIIIIIIIII\t60,64,48,97,42,28,92,36,64,58,46,31,58,10,92,97,12,49,13,28,34,63",
        "chr1\t4\tN\t22\t.aC..,$..,.A$.g.Cg*..,*.$\t?DIDIII5DD@@5DI???D5@?\tIIIIIIIIIIIIIIIIIIIIII\t61,64,82,79,35,1,52,89,35,68,17,32,66,68,82,95,100,17,70,13,15,10",
        "chr1\t5\tG\t22\tT^A.TTT.+1c*,..$....,.,,,,.^I*\tI5@55D?@?@@555?@55?DI@\tIIIIIIIIIIIIIIIIIIIIII\t62,75,51,26,66,73,52,99,10,82,44,50,98,95,83,71,82,50,64,54,37,4",
        "chr1\t6\tC\t22\t..A.+2AG.,TATA^]G,G.g.T.A...\tD@@?5D@?@?55@5?I?5@@?5\tIIIIIIIIIIIIIIIIIIIIII\t7,10,97,32,46,59,100,62,35,25,2,97,62,16,57,42,55,56,100,64,29,42",
        "chr1\t7\tN\t22\t*...,,$....,-3acg..a,...T.C*\tDD@?I@@I5D@?I55?D@??D@\tIIIIIIIIIIIIIIIIIIIIII\t68,94,4,95,73,3,3,40,41,32,98,64,6,49,15,82,68,94,8,24,77,81",
        "chr1\t8\tt\t18\tCa,c,...GAG.^I..g,.A\tDDI??II?5@?@5D55DI\tIIIIIIIIIIIIIIIIII\t52,7,100,2,54,17,7,17,62,3,5,40,47,96,49,93,70,86",
        "chr1\t9\tC\t18\t.,.$,^5.,^-,..g.,,.G^+TA,-1T\t@D?5D?D???I??5@?@?\tIIIIIIIIIIIIIIIIII\t73,12,24,13,99,99,80,85,44,66,39,74,73,18,12,73,77,98",
        "chr1\t10\tT\t14\t,..-1T.,g.CA,.A.-1T.\tD?ID@5@DDDI@55\tIIIIIIIIIIIIII\t24,40,76,16,32,93,53,97,56,54,56,76,61,94",
        "chr1\t11\tg\t22\t,..+1c..$.ttttTT*,$,+1c..Tt.T.\t?5I5@@D@??5@?55??55??I\tIIIIIIIIIIIIIIIIIIIIII\t29,13,59,57,89,40,27,61,7,43,91,85,36,57,77,32,5,64,67,77,86,29",
        "chr1\t12\tC\t18\t^-.^-.^I,,.t^-.gA..a^-..g.G,\tI?@?@DI5IIIDI@?DD?\tIIIIIIIIIIIIIIIIII\t92,78,4,80,80,12,59,17,96,39,30,60,28,73,60,45,27,63",
        "chr1\t13\tA\t14\t.,G..^-.,.,..^].,T\t@@@?DI?DI?I?5?\tIIIIIIIIIIIIII\t47,66,14,93,58,86,20,55,34,36,46,18,98,72",
        "chr1\t14\tG\t18\t.,t,.$...A^].,.-1T,..T..\t@D?@I@I5@?DDD?555?\tIIIIIIIIIIIIIIIIII\t12,50,21,55,40,9,39,5,86,99,9,50,3,31,31,80,41,25",
        "chr1\t15\tC\t22\tG,,^.,-3acgG..,.T..,+2AGGT.,,$T.^I..\tI??@5@???5@??D??55?I@?\tIIIIIIIIIIIIIIIIIIIIII\t38,47,9,15,45,48,73,80,49,61,54,7,37,22,51,70,72,20,36,34,86,53",
        "chr1\t16\ta\t22\t.gc.$,$,,^I...$GT^-.,^...^-,.^...+2AG,^].\t5@55??5I@DII?@?D??DDDI\tIIIIIIIIIIIIIIIIIIIIII\t28,25,23,97,9,95,62,4,65,46,13,39,56,69,42,61,35,100,83,65,54,74",
        "chr1\t17\tg\t101\t^],...^5t$.CcTA,^+,-3acgTt..+2AGT,,-1TCT.T...T..,$.......,,,..,T,.T.$TT.$t..T^I.T^AT.ctT..,T.t,.,,+2AG.$T..C.$,..t^5*C^...^At.^...^.T.+1c.$,.*.^5T.^+..\t@DDD?I???55?@55DDD5I@@I55D?DI5ID@@5?@?5DDDD5DI@D55D??5D@@55D5I@?D?I@@5ID@I@II@@DI?@?@55DI@D@?I?5DI??@\tIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\t76,43,71,15,15,45,63,10,47,54,84,72,85,17,89,26,36,75,87,29,38,50,14,93,86,65,3,84,27,95,95,100,47,53,39,17,100,76,65,80,2,21,39,50,27,65,95,43,21,41,76,47,64,28,83,43,8,79,23,97,46,15,61,87,66,99,88,99,45,33,9,50,65,21,13,95,22,15,86,10,20,79,40,62,30,39,25,74,70,79,18,43,55,88,12,15,5,99,53,34,59",
        "chr1\t18\tC\t18\t.A^.AT,g.....Ag,+2AGT,$*T\t?@I555?555@@D?@5I@\tIIIIIIIIIIIIIIIIII\t28,24,3,32,54,10,49,61,49,27,44,6,48,93,68,11,24,62",
        "chr1\t19\tA\t18\t.$^-C.^+,$...G,-1TtTGG.g,,,\t?D555DI@?D@55@?DD@\tIIIIIIIIIIIIIIIIII\t61,70,4,60,44,33,75,43,60,21,62,85,12,69,75,46,20,26",
        "chr1\t20\tN\t18\tcT.a.c,..C..A,,..,\t??IDD@DD?5@5D5ID@?\tIIIIIIIIIIIIIIIIII\t88,16,85,83,40,91,97,29,64,89,88,4,100,13,32,42,68,53",
        "chr1\t21\tG\t14\t.tt.$..$,,^-A..t^].,\tDI5@5@I?DDD@?@\tIIIIIIIIIIIIII\t61,33,79,99,56,8,57,52,6,94,76,39,33,85",
        "chr1\t22\tC\t18\t...$..t.g...,.,,-1T$,^..T\t5DI?D5D?IID?IDDI5?\tIIIIIIIIIIIIIIIIII\t53,81,52,93,56,70,45,51,7,92,33,4,3,42,38,57,10,49",
    };

    private static readonly string[] Read2Pileup =
    {
        "chr1\t1\tg\t14\t,AA$t,+2AGC..c.A^],,+2AG.\tDI?@?I@I@5IIID\tIIIIIIIIIIIIII\t85,32,34,28,61,65,57,87,28,90,4,50,23,100",
        "chr1\t2\tg\t18\t.....,...A,.$.T,^AT..\t5@?IDI5I5?@5DD?@5I\tIIIIIIIIIIIIIIIIII\t32,40,13,85,47,29,80,88,51,10,5,69,92,76,87,74,32,67",
        "chr1\t3\tg\t18\t.T.^A.$CT.T..C.^.A.^5c$.T*\t??@5D5?55@II???I?5\tIIIIIIIIIIIIIIIIII\t98,26,34,79,85,31,89,82,8,7,43,2,58,50,98,5,12,76",
        "chr1\t4\tN\t14\t^.,.^.A$T...ag...Cg\tDI55@@?5I?5I5?\tIIIIIIIIIIIIII\t26,49,50,55,91,38,81,72,74,34,56,50,34,49",
        "chr1\t5\tG\t22\t..,.TA.....*,.,T.,*t..$\t@?DD?I5@5I5@I@5I5@DI?D\tIIIIIIIIIIIIIIIIIIIIII\t61,62,35,69,17,94,5,71,83,21,78,86,31,57,57,21,94,51,46,11,98,28",
        "chr1\t6\tC\t14\t,A..,,.A.A.,$.,\t?55I?@?5I?5DII\tIIIIIIIIIIIIII\t21,73,43,5,6,54,59,65,67,44,30,47,78,79",
        "chr1\t7\tN\t18\t,.^-T.A.^Ag^5AT$,*.,,+2AGtcC^.g\t@D??I5DD?@II?5?D5@\tIIIIIIIIIIIIIIIIII\t53,46,37,39,81,46,36,25,59,34,16,84,39,98,67,12,57,14",
        "chr1\t8\tt\t14\t.G$.C....C,,.+2AG..$\t@DDI?D?@@@I???\tIIIIIIIIIIIIII\t83,43,14,75,61,75,12,12,56,73,46,45,8,24",
        "chr1\t9\tC\t14\t.A..^..^+..AA.^5...,\t5@5?@DD5@5I55D\tIIIIIIIIIIIIII\t26,6,39,43,57,66,52,53,53,43,7,62,57,72",
        "chr1\t10\tT\t18\tg,.^.CC,c$^-..,.GC.a..G\tII55?@@II@D5I?5@I@\tIIIIIIIIIIIIIIIIII\t50,75,97,77,97,29,11,10,49,71,66,95,91,94,32,92,98,95",
        "chr1\t11\tg\t14\t.TA$Ac...Ta$,^...$C\t5@5D5D5DI@DDII\tIIIIIIIIIIIIII\t5,73,51,87,98,57,51,89,23,85,10,100,47,63",
        "chr1\t12\tC\t14\t^+,.$,+2AG.A,.GA.$,.TA\tDII5@I@II@5@I5\tIIIIIIIIIIIIII\t91,51,40,44,29,79,37,18,100,66,95,59,27,62",
        "chr1\t13\tA\t22\t.C...c.,.....G^+*.$^-*^-GC,.C\t?DDDI@5DD5@5??I?5?DDD?\tIIIIIIIIIIIIIIIIIIIIII\t8,64,87,43,68,45,97,21,38,21,40,46,30,32,64,38,46,13,16,69,29,71",
        "chr1\t14\tG\t22\t..$.^+,T..+1c$A.T...A^-..A..,$Tc\tDD55I??D?5D5555@55I5?I\tIIIIIIIIIIIIIIIIIIIIII\t93,72,45,83,18,88,64,57,99,87,11,49,73,18,79,79,3,34,27,52,24,38",
        "chr1\t15\tC\t22\t..a..G^+..A.,.$,A..,,.GT.\tI5?@I@?I?@???D5?II5D5I\tIIIIIIIIIIIIIIIIIIIIII\t45,40,31,1,75,13,86,38,72,3,79,1,75,61,75,37,24,44,41,95,87,80",
        "chr1\t16\ta\t14\t..,-1T.G.$G.t.G*^].,+2AG$\t?D55IID@?D@D@5\tIIIIIIIIIIIIII\t22,1,82,79,77,66,45,77,31,64,49,72,16,23",
        "chr1\t17\tg\t101\t^+.tC,^.,.A,..,..C,,$C.$.,TaT.$,AC,^+AT,-3acg,TtA$At..T,C..C,T..c,-3acg..$AT.tA^.,*c.C,a,.^]CA,.Tt.,+2AG$T*A..-1T,,at$,C.^+At,c.+1c..**.,,..\t5I???II?5@ID?@5@DII@@5@D?IDIII55DDD5I@5DI5I5??@5@@D@D5D@5555?55@D5@@@I??@D?DDD?@D@55??5@5D@@ID@?D?5?I\tIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\t88,83,61,26,76,51,34,33,15,99,80,68,11,1,64,89,29,33,56,71,55,51,48,9,60,67,59,47,68,56,18,99,58,30,69,84,23,85,75,49,9,44,71,46,16,78,96,20,47,46,35,73,10,81,74,42,43,80,48,94,39,89,84,56,14,38,37,51,70,81,63,95,94,4,11,37,67,84,22,6,19,9,15,47,34,50,95,21,74,1,76,99,93,28,71,9,27,4,63,72,87",
        "chr1\t18\tC\t18\t.G.^]A.A.T,A$A...^...,$^Aa\t?I?II?5D?I5?5@DD@D\tIIIIIIIIIIIIIIIIII\t77,98,13,69,2,58,87,22,82,11,10,45,77,8,19,66,51,19",
        "chr1\t19\tA\t14\tG*...C,GC**..$,\t5@?@I??5D?@?D5\tIIIIIIIIIIIIII\t82,82,31,90,72,52,36,55,3,64,100,54,64,93",
        "chr1\t20\tN\t14\tT.CtgCc*G,C..,\tII5@IDI5D@@5I5\tIIIIIIIIIIIIII\t85,74,41,15,21,10,63,9,38,95,13,12,5,4",
        "chr1\t21\tG\t22\tc^IaA.-3acga.Tt^5A..C.C,^+..^].^],..$C\t@?555II?5I@D5I@5?5?@I@\tIIIIIIIIIIIIIIIIIIIIII\t19,70,77,41,83,90,20,2,35,52,58,43,25,29,11,44,34,18,10,1,27,15",
        "chr1\t22\tC\t14\t^.T.^I..AA$,,.-3acgT..A.\t@?I@@D55DDI@D?\tIIIIIIIIIIIIII\t9,81,12,85,99,79,93,34,55,33,26,64,89,91",
    };

    private static void AssertDamageRows(
        IReadOnlyList<OncologyAnalyzer.GivEstimate> actual,
        (string Type, long Count, double Frequency, double Giv)[] expected)
    {
        Assert.That(actual.Select(r => r.VariantType), Is.EqualTo(expected.Select(e => e.Type)));
        Assert.Multiple(() =>
        {
            for (int i = 0; i < expected.Length; i++)
            {
                Assert.That(actual[i].Count, Is.EqualTo(expected[i].Count), expected[i].Type);
                Assert.That(actual[i].Frequency, Is.EqualTo(expected[i].Frequency).Within(1e-12), expected[i].Type);
                Assert.That(actual[i].GivScore, Is.EqualTo(expected[i].Giv).Within(1e-12), expected[i].Type);
            }
        });
    }

    [Test]
    public void EstimateDamage_DefaultOptions_MatchesDamageEstimatorScript()
        => AssertDamageRows(OncologyAnalyzer.EstimateDamage(Read1Pileup, Read2Pileup), new (string, long, double, double)[]
    {
        ("A_A", 13L, 0.684210526315789, 1.08333333333333),
        ("C_A", 10L, 0.142857142857143, 0.761904761904762),
        ("C_C", 44L, 0.628571428571429, 1.05864661654135),
        ("C_T", 6L, 0.0857142857142857, 0.914285714285714),
        ("G_A", 6L, 0.09375, 1.09375),
        ("G_G", 38L, 0.59375, 0.944602272727273),
        ("G_T", 12L, 0.1875, 1.3125),
        ("T_T", 12L, 0.631578947368421, 0.923076923076923),
    });

    // --qualityscore 25 --min_coverage_limit 18 --max_coverage_limit 500
    [Test]
    public void EstimateDamage_CustomFilters_MatchesDamageEstimatorScript()
        => AssertDamageRows(
            OncologyAnalyzer.EstimateDamage(Read1Pileup, Read2Pileup, new OncologyAnalyzer.DamageEstimationOptions(25, 18, 500)),
            new (string, long, double, double)[]
    {
        ("C_A", 14L, 0.137254901960784, 0.823529411764706),
        ("C_C", 62L, 0.607843137254902, 0.911764705882353),
        ("C_T", 11L, 0.107843137254902, 2.26470588235294),
        ("G_A", 2L, 0.0476190476190476, 0.441558441558442),
        ("G_G", 28L, 0.666666666666667, 1.09677419354839),
        ("G_T", 7L, 0.166666666666667, 1.21428571428571),
    });

    [Test]
    public void EstimateDamage_NullOrEmptyInput()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.EstimateDamage([], []), Is.Empty);
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.EstimateDamage(null!, []));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.EstimateDamage([], null!));
        });
    }

    #endregion

    #region Read-orientation model (GATK LearnReadOrientationModel / ReadOrientationFilter)

    // (context, alt, refF1R2, refF2R1, altF1R2, altF2R1, other, number of identical sites)
    private static readonly (string, char, int, int, int, int, int, int)[] OrientationSiteGroups =
    {
        ("CCG", 'A', 20, 22, 0, 0, 0, 40),
        ("CCG", 'A', 50, 48, 0, 0, 1, 25),
        ("CCG", 'A', 150, 160, 0, 0, 0, 5),
        ("CCG", 'A', 18, 20, 0, 1, 0, 6),
        ("CCG", 'A', 30, 25, 0, 3, 0, 4),
        ("CCG", 'A', 40, 41, 0, 2, 0, 3),
        ("CCG", 'A', 25, 24, 1, 0, 0, 1),
        ("CCG", 'A', 30, 30, 12, 11, 0, 2),
        ("CGG", 'T', 33, 30, 0, 0, 0, 30),
        ("CGG", 'T', 41, 39, 1, 0, 0, 5),
        ("CGG", 'T', 28, 29, 4, 0, 0, 3),
        ("CGG", 'T', 0, 0, 25, 27, 0, 1),
        ("ACG", 'T', 35, 36, 0, 0, 0, 50),
        ("ACG", 'T', 22, 20, 3, 0, 0, 4),
        ("CGT", 'A', 27, 29, 0, 0, 0, 45),
        ("CGT", 'A', 30, 31, 0, 2, 0, 3),
        ("CGT", 'A', 20, 25, 9, 10, 0, 2),
        ("AGA", 'T', 100, 110, 0, 0, 0, 20),
    };

    private static IReadOnlyDictionary<string, OncologyAnalyzer.ReadOrientationPrior> LearnReferencePriors()
        => OncologyAnalyzer.LearnReadOrientationModel(OrientationSiteGroups.SelectMany(g => Enumerable.Repeat(
            new OncologyAnalyzer.ReadOrientationSite(g.Item1, g.Item2, g.Item3, g.Item4, g.Item5, g.Item6, g.Item7), g.Item8)));

    // Expected: the prior table written by `gatk LearnReadOrientationModel` (4.6.1.0) for these sites; state order
    // f1r2_a..f1r2_t, f2r1_a..f2r1_t, hom_ref, germline_het, somatic_het, hom_var.
    [Test]
    public void LearnReadOrientationModel_MatchesGatkPriorTable()
    {
        var expected = new (string Context, double[] Pi, int N, int NAlt)[]
        {
            ("CGG", new[] { 7.936507936507937E-4, 7.936507936507937E-4, 0.0, 0.14097201710589863, 7.936507936507937E-4, 7.936507936507937E-4, 0.0, 9.480206384814022E-4, 0.8275267462034978, 0.001444319554061906, 0.017204184571194468, 0.008730108752262523 }, 125, 25),
            ("ACG", new[] { 9.523809523809527E-4, 0.0, 9.523809523809527E-4, 0.0664035006972327, 9.523809523809527E-4, 0.0, 9.523809523809527E-4, 9.52463467466257E-4, 0.9058200243438904, 0.0021409175283689788, 0.019921189201136988, 9.523809523809527E-4 }, 104, 9),
            ("CCG", new[] { 9.480206384814022E-4, 0.0, 7.936507936507937E-4, 7.936507936507937E-4, 0.14097201710589863, 0.0, 7.936507936507937E-4, 7.936507936507937E-4, 0.8275267462034978, 0.001444319554061906, 0.017204184571194468, 0.008730108752262523 }, 125, 25),
            ("CGT", new[] { 9.52463467466257E-4, 9.523809523809527E-4, 0.0, 9.523809523809527E-4, 0.0664035006972327, 9.523809523809527E-4, 0.0, 9.523809523809527E-4, 0.9058200243438904, 0.0021409175283689788, 0.019921189201136988, 9.523809523809527E-4 }, 104, 9),
        };

        var priors = LearnReferencePriors();

        Assert.That(priors, Has.Count.EqualTo(64));
        Assert.Multiple(() =>
        {
            foreach (var e in expected)
            {
                var prior = priors[e.Context];
                Assert.That(prior.Probabilities, Is.EqualTo(e.Pi).Within(1e-12), e.Context);
                Assert.That((prior.NumExamples, prior.NumAltExamples), Is.EqualTo((e.N, e.NAlt)), e.Context);
            }

            // Contexts without alternate records keep the flat prior (0 for the two artifacts "to the reference").
            Assert.That(priors["AGA"].NumExamples, Is.Zero);
            Assert.That(priors["AGA"].Probabilities[(int)OncologyAnalyzer.ReadOrientationState.F1R2G], Is.Zero);
            Assert.That(priors["AGA"].Probabilities[(int)OncologyAnalyzer.ReadOrientationState.HomRef], Is.EqualTo(0.1).Within(1e-12));
        });
    }

    // Expected: LearnReadOrientationModelEngine.computeResponsibilities (GATK 4.6.1.0) with givenNotHomRef on the
    // table above, maximised over the F1R2/F2R1 states of the alternate base as ReadOrientationFilter does.
    [TestCase("CCG", 'A', 20, 22, 0, 12, 0.9994552710875153)]
    [TestCase("CCG", 'A', 20, 22, 6, 6, 8.785444774882824E-6)]
    [TestCase("CCG", 'A', 90, 95, 1, 14, 0.9983248074312171)]
    [TestCase("CGG", 'T', 30, 28, 9, 0, 0.9992339838204157)]
    [TestCase("CGG", 'T', 30, 28, 0, 9, 0.8976700833156913)]
    [TestCase("ACG", 'T', 25, 27, 6, 0, 0.9948474380449336)]
    [TestCase("CGT", 'A', 25, 27, 0, 6, 0.9948474380449336)]
    [TestCase("AGA", 'T', 40, 40, 8, 0, 0.9942495127535363)]
    [TestCase("CCG", 'A', 5, 4, 0, 1, 0.9590959782110634)]
    [TestCase("CCG", 'A', 300, 310, 2, 40, 0.9999784268877472)]
    public void CalculateReadOrientationArtifactProbability_MatchesGatk(
        string context, char alt, int refF1R2, int refF2R1, int altF1R2, int altF2R1, double expected)
    {
        double p = OncologyAnalyzer.CalculateReadOrientationArtifactProbability(
            LearnReferencePriors()[context],
            new OncologyAnalyzer.ReadOrientationSite(context, alt, refF1R2, refF2R1, altF1R2, altF2R1));

        Assert.That(p, Is.EqualTo(expected).Within(Math.Max(1e-15, expected * 1e-8)));
    }

    [Test]
    public void ReadOrientationModel_InvalidInput()
    {
        var priors = LearnReferencePriors();
        var site = new OncologyAnalyzer.ReadOrientationSite("CCG", 'A', 10, 10, 0, 5);

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.LearnReadOrientationModel(null!));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.LearnReadOrientationModel([site with { ReferenceContext = "CC" }]));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.LearnReadOrientationModel([site with { AlternateAllele = 'C' }]));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalculateReadOrientationArtifactProbability(priors["CGG"], site));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CalculateReadOrientationArtifactProbability(priors["CCG"], site with { RefF1R2 = -1 }));
            Assert.That(OncologyAnalyzer.CalculateReadOrientationArtifactProbability(priors["CCG"], site with { ReferenceContext = "NCG" }), Is.Zero);
        });
    }

    #endregion
}
